# What I learned writing a JPEG encoder and decoder

## Colour is split before anything is thrown away

The eye sees fine detail in brightness and only coarse detail in colour. So the
first step moves each pixel from RGB to YCbCr: Y is brightness, a weighted sum
that leans on green, and Cb and Cr are how far blue and red stand from it. JFIF
fixes the equations and keeps all three at full range, 0 to 255. White is
(255, 128, 128) and pure red is (76.2, 85.0, 255.5); the test checks those by
hand, and checks the whole conversion against Pillow's own to within one level.

Then 4:2:0 keeps one Cb and one Cr for every 2x2 square of pixels, the mean of
the four. That is half the data gone before the DCT has started, and on a
photograph it costs little. On the ray-traced render at quality 75, 4:2:0 is
18,254 bytes against 21,670 for full colour, for 0.56 dB less PSNR. On a
picture built to defeat it, saturated stripes three pixels wide, it is a
disaster: 13.9 dB against 32.5, and it stays at 14 dB even at quality 100,
because no quantization setting can bring back colour that was averaged away.

With 4:2:0 the unit of the file is a 16x16 square (an MCU): four luma blocks,
left to right and top to bottom, then one Cb block and one Cr block. The
picture is padded out to whole MCUs by repeating the last row and column. The
padding is never shown, but it is coded: repeating the edge makes the padded
block smooth, where filling it with something else makes a sharp step that
costs bits and rings back into the real pixels.

## Why 8x8 and the DCT

The DCT turns 64 pixel values into 64 amplitudes of 2-D cosine patterns, from
the flat average (DC) up to a fine checkerboard. It loses nothing by itself: it
is a rotation, and with floats it runs backwards exactly. What it buys is that
on real pictures nearly all the energy lands in a few low-frequency numbers, and
the high ones are small. A flat block of 127 becomes DC 1016 and 63 zeros. One
horizontal cosine of amplitude 100 becomes a single number, 565.685, which is
1/4 times 1/sqrt(2) times 100 times 8 rows times 4 (the sum of cos squared over
8 samples); the test has both, worked by hand.

The 8x8 size is a compromise. Bigger blocks compact better but cost more and
smear any edge across more pixels; smaller ones compact too little. The edges
between blocks are where JPEG's blockiness comes from at low quality, because
each block is rounded on its own.

The formula has four nested sums, 64 multiplies per output and 4,096 per block.
It is separable, so this does rows then columns, 1,024 multiplies. The test
keeps the four-sum textbook formula as a separate function and checks the fast
one against it on random blocks to 1e-9. Even so the DCT is where the time goes:
about 240 microseconds a block, so about 1.3 of the 1.9 seconds the render
takes at 4:2:0 (median of five, in one process).

## Quantization is where the loss is

Every amplitude is divided by a number from a table and rounded, and that is the
only step that loses anything on purpose. The tables in Annex K of the standard
have small divisors at the top left and big ones at the bottom right, so the
fine detail is cut the hardest. The chroma table is mostly 99.

The quality number is not in the standard. It is the Independent JPEG Group's
formula: below 50 the table is scaled by 5000/q percent, above 50 by 200 - 2q,
and the result is clamped to 1..255. So 50 is the printed table, 75 halves it,
and 100 is all ones. Because this matches libjpeg, the test can ask Pillow to
read the tables out of our file and out of its own at the same quality, and
they must be equal at every quality tried. That one check caught every scaling
mistake I made on purpose, and the zigzag ones too.

Quality 100 is not lossless. All the divisors are one, but the colour
conversion and the DCT output are still rounded to whole numbers, so most
pixels come back exact and some come back one level off.

### A flat colour is not always better at higher quality

I expected a flat colour to come back nearly perfect at any quality. It did
not: a 200, 100, 50 square came back 5 levels off at quality 10, and its PSNR
was 36.4 dB at quality 10, 49.9 at 25, and then 45.9 at 50, worse than 25. A
flat block is only a DC value, so the error is just how far that value sits from
the nearest multiple of the DC divisor, and that does not shrink smoothly as the
divisor does. Pillow's encoder gives exactly the same numbers. The test now asks
that a flat colour is no further off than Pillow's and exact from quality 75 up,
and leaves it out of the "PSNR rises with quality" check.

### Rounding a half, and the float noise in front of it

I first rounded halves away from zero, as libjpeg does, and wrote a check that
-2.5 became -3. Swapping in Python's `round`, which rounds halves to even, did
not fail it, because the float DCT of that block was a hair below -2.5, not
-2.5. On every test picture at four qualities the two gave byte-identical files,
so I decided rounding did not matter, switched to `round`, and wrote that down.

It did matter. To check that AC values never outgrow their size class (below), I
added the block with the largest AC amplitude there is, a checkerboard that puts
everything at frequency (4, 4). Its amplitude is exactly -1020, and at quality 25
the divisor there is 136, so the quotient is exactly -7.5. Pillow's file came
back perfect. Ours came back at 29.5 dB, because the float DCT said
-1019.9999999999992, which rounds to -7 whichever rule is used, and -7 times 136
is 68 short. So the fix is two parts: round the DCT output to six decimals to
snap off the float noise, then round halves away from zero. Going back to
`round` now fails the -2.5 check and that block, and dropping the snap fails
that block alone.

The lesson I take is that "byte-identical on my test pictures" only covered
pictures where exact halves never came up, and real ones rarely make them. The
pictures that do are the artificial, exact ones, which is a reason to keep some.

## Zigzag and run lengths

After quantizing, most of the 64 numbers are zero, and the zeros cluster at the
high frequencies. Reading the block in zigzag, along the anti-diagonals from the
top left, puts the low frequencies first and the zeros together at the end. The
table is hard-coded; the test builds it a second way, by walking the diagonals,
and compares.

The DC value is sent as the change from the previous block of the same channel,
because neighbouring blocks have similar averages. Each AC value that is not
zero is sent as a pair (how many zeros before it, its size class) and then its
bits. A run of more than 15 zeros needs a ZRL symbol, meaning sixteen zeros,
and when the rest of the block is zero an EOB ends it early.

A value is sent as its size class s, the number of bits in its magnitude, then
s bits: the value itself if positive, and value - 1 in s bits if negative. So 5
is size 3, bits 101, and -5 is size 3, bits 010, the first one's complement.
That is in the test by hand.

The tables only go up to size 10 for AC values and 11 for DC differences, and
that is enough without any clamping. The biggest an AC amplitude can get from
samples between -128 and 127.5 is at the (4, 4) checkerboard, where every cosine
product is 0.5: 64 samples times 0.5 times about 128, over 4, is 1,022, inside
size 10's limit of 1,023. DC lies between -1,024 and 1,020, so a difference is
at most 2,044, inside size 11's 2,047. The checkerboard is in the test.

## Huffman

The symbols (DC size classes, AC run and size pairs) are Huffman coded. Annex K
gives four tables, DC and AC for luma and chroma, built from statistics of a set
of test pictures. They are not optimal for any one picture, but they are what
most encoders use by default, Pillow included unless asked to optimize, which is
why the coded data here comes out within 3% of Pillow's from quality 25 to 90.
With `--optimize` it builds its own; see below.

As in DEFLATE, a table is sent as counts: how many codes of each length 1 to 16,
then the symbols in order. Both sides build the same canonical codes from that.
The test checks codes printed in the standard (luma EOB is 1010, ZRL is
11111111001, DC size 11 is 111111110), not codes computed by another copy of my
own loop, and checks each AC table has all 162 symbols exactly once.

## Byte stuffing

Markers in a JPEG are 0xFF and a code byte. The coded data is arbitrary bits, so
it can contain 0xFF too, and a decoder would take it for a marker. So after every
0xFF byte in the data the encoder writes 0x00, and the decoder drops it. The last
byte is padded with one bits.

It is easy to think 0xFF would be rare. It needs eight one bits lined up with a
byte, and long runs of ones come from long codes. The flat colour never has one,
the render at quality 25 has 11, at 75 has 89 and at 100 has 667. With stuffing
switched off, Pillow refused the files with "broken data stream". With the last
byte padded with zeros instead of ones, Pillow read every file without
complaint; only the hand-built checks of the bit writer noticed. A decoder does
not look at the padding, so a check through the decoder can never catch it.

## Checking it with someone else's decoder

The rule from the gzip project holds here: if my own decoder read my own files,
a misunderstanding shared by both would pass. So every file is decoded by Pillow
(libjpeg), and the test measures the pixels it got back against the originals,
at six qualities and both subsamplings, on a flat colour, two gradients, a
text-like black and white pattern, colour stripes, 17x9 noise, the
checkerboard block above and the ray-traced render. PSNR must rise with quality
(except for the flat colour and the checkerboard, which are one coefficient
each), must be within 0.3 dB of Pillow's own encoder at the same settings (3.5
dB at quality 100, below), and the file must be no more than 5% bigger than
Pillow's.

At quality 100 ours is behind Pillow on hard edges: 63.0 dB against 65.9 on the
black and white pattern, 54.1 against 54.6 on the stripes at 4:4:4. Every
pixel there is either exact or one level off; ours has 405 off by one out of
12,288 values, Pillow's 207. My guess is that libjpeg's integer forward DCT and
the integer inverse DCT Pillow decodes with are a matched pair whose rounding
partly cancels, and a float DCT does not share it. I have not tested that. On
smooth gradients at quality 100 ours is the smaller file by up to 21% (1,997
bytes against 2,518) at slightly higher PSNR, which may be the same rounding
from the other side.

Every check was shown to fail by breaking the code on purpose, one breakage at a
time, on a copy, and running the tests against it:

| breakage | caught by |
| --- | --- |
| zigzag entries 1 and 2 swapped | diagonal walk; quantization tables differ from Pillow's; PSNR against Pillow |
| no byte stuffing | bit writer by hand; Pillow could not read the file |
| DC not differenced | hand-coded block; flat colour further off than Pillow; PSNR |
| quality scaling 200 - q instead of 200 - 2q | quality 50, 75 and 100 tables by hand; tables differ from Pillow's |
| scaling below 50 off by one (5000 / (q + 1)) | quality 25, 10 and 1 tables by hand; tables differ from Pillow's |
| 4:2:0 chroma taken one row down | PSNR against Pillow (gradients, stripes) |
| 4:2:0 chroma taken one column right | PSNR against Pillow |
| padding with the first column, not the last | PSNR and size against Pillow, only on 17x9 and 33x21 |
| rounding toward zero | -2.5 to -3; flat colour further off than Pillow; PSNR |
| halves rounded to even (`round`) | -2.5 to -3; PSNR on the checkerboard block |
| float noise not snapped before rounding | PSNR on the checkerboard block (only that) |
| DCT with C(0) = 1 | flat, cosine and textbook DCT checks; hand-quantized block |
| DCT transposed | cosine block; textbook formula; PSNR |
| colour coefficient 0.587 as 0.578 | YCbCr by hand; YCbCr against Pillow's; flat colour |
| negative values sent as v, not v - 1 | size classes by hand; hand-coded block; PSNR |
| canonical codes not shifted between lengths | codes printed in Annex K; hand-coded block; PSNR |
| an AC luma symbol duplicated | AC table completeness |
| ZRL counting 15 zeros, not 16 | hand-coded block; PSNR on stripes |
| EOB sent even after a last nonzero value | PSNR (4 dB); PSNR rises with quality |
| last byte padded with zeros | bit writer by hand; hand-coded block (not Pillow) |
| luma blocks in an MCU column first | PSNR against Pillow |
| DQT written in natural order | tables differ from Pillow's |
| no level shift | flat colour 205 off; PSNR |
| `-q` ignored on the command line | command line checks |
| image size not validated | bad input refused (it crashed with IndexError) |
| quality range not validated | quality 0 and 101 refused |
| `encode_block` returning the previous DC | its return value; PSNR |
| SOF width and height swapped | Pillow read the wrong size |
| SOF saying 1x1 luma sampling with 4:2:0 data | Pillow sees the wrong sampling; PSNR |
| `--444` ignored | command line reads the sampling back |
| default output name wrong | default output name |
| quantization table read in zigzag places | hand-quantized block; PSNR |

Three of these first made the test crash instead of report: no stuffing made
Pillow raise inside the loop, a missing symbol raised KeyError in the code
lookup before the completeness check ran, and an unvalidated size raised
IndexError where the check only caught ValueError. Each still failed the run,
but a crash stops every later check, so the loop now reports a file Pillow
cannot read and carries on, the completeness check runs first, and the input
checks report any other exception as a failure.

The padding breakage is the weakest catch. Repeating the first column instead of
the last only changes pixels nobody sees. It made 11 checks fail, all on the
17x9 and 33x21 pictures, through the extra ringing and bits it causes there.

## Optimized Huffman tables

`--optimize` does what `jpegtran -optimize` and libjpeg's `optimize_coding`
do. The coefficients are worked out once and kept. A first pass runs them
through the same `encode_block` that writes the file, but with a stand-in for
each code table that counts every symbol asked for and writes nothing. So the
counts cannot disagree with what the second pass sends: there is no second
copy of the run-length logic to drift. Then four tables are built from the
counts, and the second pass writes the data and the DHT with them.

### Why per-image tables help

The Annex K tables were built from someone else's pictures. They give every
one of the 162 AC symbols a code, used or not, and their lengths match average
statistics, not these. On the ray-traced render at quality 75 and 4:2:0 the
coded data went from 17,645 bytes to 17,007 (3.6%), and the DHT from 420 bytes
to 154, because it lists only the symbols used. At quality 25 the data went
from 8,578 to 7,171 (16%): low quality makes far more zeros and EOBs than the
standard tables expect, so their lengths are further off. On a small picture
the table is most of the saving. The flat colour drops from 636 bytes to 279,
and 279 is exactly 16 bytes under Pillow's optimized file, the same header
difference as before, so the tables and data come to the same size as
libjpeg's.

### The 16-bit limit

DHT sends how many codes have each length from 1 to 16, so no code may be
longer. Plain Huffman has no such limit. Counts that grow like Fibonacci
numbers make each merge swallow the last one, and the tree goes one level
deeper per symbol. The test uses 30 counts starting 2, 3, 5: with the dummy's 1
added, a plain Huffman built with `heapq` in the test is 30 deep.

Annex K.3 fixes the lengths afterwards. While there is a code longer than 16,
take two sibling codes at that length. One moves up into their parent's place.
The other goes beside a code from the longest shorter length that has one,
which becomes two codes one bit longer. Each step keeps the code space exactly
full. The Fibonacci table comes out as BITS 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0,
1, 1, 2, 15. The render did not need it, but came close: its longest code was
13 bits at quality 25 and 15 bits at quality 90, both in the luma AC table.

The arithmetic in that step is easy to get wrong in a way that never ends:
adding one leaf instead of two below made the loop spin forever, so the test
builds the tables in a thread with a ten second limit and reports a build
that does not finish.

### The all-ones code

The standard forbids a code made only of one bits, so that the ones used to
pad the last byte (and the 0xFF before a marker) can never read as a whole
code. libjpeg's answer, which is in K.2, is a dummy symbol 256 with count 1.
Ties between equal counts go to the higher symbol, so the dummy is always
taken first and ends up deepest. After the lengths are counted, one code is
taken off the longest length. Canonical codes run upwards, so the code removed
is the last one, the all-ones code. The dummy is never sent and never listed.

That gives three properties the test checks from the outside, on a table
worked by hand, one symbol alone, the Fibonacci counts, and random counts of
2, 5, 40 and 162 symbols:

- every symbol with a count is listed once, and no other;
- the Kraft sum of the lengths is 1 minus one code of the longest length, so
  the code is complete except one slot;
- no code is all ones, and none is the start of another.

The hand table is counts 4, 2, 1. With the dummy's 1: the dummy and C merge
into 2, that and B into 4, that and A into 8. So A is 0, B is 10, C is 110,
and 111 is the dummy's, left unused. The one-symbol table gets the code 0 and
not an empty code, because the dummy gives it something to merge with.

The test also bounds the cost of each table with a separate Huffman: at least
what plain Huffman on the counts needs, and with no limit needed, no more than
plain Huffman on the counts plus the dummy.

### Breaking it on purpose

As before, one breakage at a time, on the encoder, with the test run against
it and the encoder restored after each:

| breakage | caught by |
| --- | --- |
| K.3 length limit not applied | symbols lost from the Fibonacci table; Fibonacci cost below Huffman |
| no dummy symbol, nothing removed | hand table; all-ones code; Kraft sum; one symbol gets no code; Pillow could not read 54 files |
| luma blocks counted into the chroma tables | the second pass found symbols with no code (KeyError) |
| Cr blocks not counted | the same, on 51 files |
| DHT written from the standard tables | Pillow decoded different pixels (92 files) |
| `optimize` silently ignored | optimized file not smaller than the standard one |
| K.3 adds one leaf below, not two | the Fibonacci build did not finish |
| dummy taken from the shortest length | Kraft sum; hand table; cost against Huffman |
| DC prediction carried over from the counting pass | Pillow decoded different pixels; missing symbols |
| `--optimize` ignored on the command line | command line check |
| optimize on by default | the hash of every default file; optimized not smaller |
| ties go to the lower symbol | nothing |

The last one passed, and I left it. The point of the tie rule is that the dummy
ends up deepest, so the code taken off the longest length is its own. With the
other rule the dummy can sit higher up, and a real symbol is then listed at a
length it was not built with. But the removal works on the count of lengths,
not on the dummy, so what is sent is still a valid code with the all-ones slot
free, and every check on it still holds. It can only cost bits. I kept the
libjpeg rule because then the lengths are exactly the tree's.

The first three runs taught me about the test, not the code. The missing dummy
first crashed the test with `max()` of an empty list on the one-symbol table,
and the K.3 slip hung it, which is why the table checks now run in a thread
with a time limit and report either as a failure. Counting from the wrong
component never makes a bad file: the second pass stops with KeyError on a
symbol its table does not have, and the whole-file loop reports that and
carries on. With no dummy, the command line check is still the one place a
file Pillow cannot read stops the run, but it is the last check.

To show the default output is unchanged, the test hashes every file it writes
without `optimize` and compares the hash with the one I recorded from the
encoder before the option existed. The coefficients are now worked out before
any are coded, but the order and the bits are the same.

## Reading it back

`decode(data)` returns the width, the height and the RGB pixels of a baseline
JPEG, and `python jpeg.py -d IN.jpg -o OUT.png` writes them out (Pillow only
writes the PNG). It reads SOF0 with 8-bit samples, one component (greyscale)
or three (YCbCr) at 4:4:4, 4:2:2 or 4:2:0, the DQT, DHT, SOS and DRI segments,
restart markers and byte stuffing, and skips APPn and COM. The steps are the
encoder's run backwards: Huffman codes to (zeros, size) pairs, zigzag undone,
times the table, inverse DCT, chroma upsampled, YCbCr to RGB.

### Testing only on other people's files

The rule from the encoder is turned around, as it was for inflate in the
deflate project: the decoder is tested on files Pillow (libjpeg) wrote, and
its pixels are compared with Pillow's own decoding of the same file. If it
were tested on this project's files, an encoder and a decoder that shared a
misreading of the standard would agree with each other and pass. The files
cover every picture in the test at qualities 10, 50, 90 and 100 (the render at
75), each of Pillow's three subsamplings, greyscale, `optimize=True`, restart
markers every MCU, every three MCUs and every MCU row (Pillow 12.3 calls the
options `restart_marker_blocks` and `restart_marker_rows`), odd sizes 17x9 and
33x21, and the ray-traced render re-encoded by Pillow. It reads this
project's own files too, but never only them.

### The trust boundary

An encoder only sees pixels it was handed. A decoder reads whatever bytes
arrive, so every length, count and table id in the file is checked before it
is used, and a broken file raises `ValueError` with a reason. The test has a
hand-built case for each: a cut file, no SOI, an unknown marker, a DHT with
three one-bit codes, a DHT with 257 codes, Huffman and quantization tables
that were never defined (one of them Pillow's own abbreviated file, written
with `streamtype=2`), a run of ones that matches no code, restart markers out
of order, and a DC difference and an AC value too big for 8-bit samples. Then
every one of the 773 truncations of a 773-byte Pillow file, the scan cut at
each of its 148 bytes with the EOI put back, and 300 seeded random bit flips
across two files. Of the flips, 191 still decode to a picture of the right
size and every other one is refused with `ValueError`, never anything else.

A file can also be valid and simply not something this reads. Lossless,
hierarchical and 12-bit files are refused by name, for example "lossless
(SOF3) JPEGs are not supported, only sequential and progressive DCT ones". The test checks that wording on a real file
with its SOF0 marker or precision byte changed.

Sizes in the header are not trusted either. One flipped bit can turn a width of
17 into 32,785, so a block is only made when a scan's data reaches it, and a
header that promises more than the data holds runs out of bits before it has
cost much memory. Progressive files make this harder, see below.

### Running out of bits, and a misleading message

Each restart interval's coded bytes are turned into a string of bits, with
padding after the end so that peeking 16 bits ahead is always safe, and after
each block the reader checks it has not gone past the real end. I first
padded with ones. Then I broke the decoder by removing that end check, and no
test failed: a truncated file had lost its EOI, so it was refused before
decoding started. So I added the scan cut short with the EOI put back. With
ones as padding, all but one of those cuts were refused with "a Huffman code
matches nothing", because the all-ones code is the one every table leaves out. That
is true and useless to someone with a cut-off download. libjpeg pads with
zeros, and the all-zeros code always exists, so running out reads as ordinary
codes until the block check says "the scan data ends in the middle of a
block". With zeros, all 148 cuts give that message, and removing the end check
fails all 148.

### Restart markers

DRI sets an interval in MCUs. After each interval the encoder pads to a whole
byte, writes RST0 to RST7 in turn, and starts every DC prediction again from
zero, so damage in one interval cannot spread into the next. The reader finds
the markers first, while it removes the stuffing, so each interval is decoded
from its own bits, and it checks there are exactly as many markers as the
interval needs, in order. Pillow's `restart_marker_blocks=1` on the render
writes 919 of them, one between each pair of its 920 MCUs. With the DC
prediction carried across a marker, the render came back at 8.65 dB against
Pillow's decoding, and only the restart files failed. A marker may have extra
0xFF fill bytes in front of it, and the test puts two before RST1.

### Progressive files

A progressive file sends the same quantized coefficients as a baseline one,
in several passes instead of block by block, so a viewer can show a blurry
picture early and sharpen it. Each scan (Annex G) covers a band of zigzag
positions, Ss to Se, at a precision: Al is how many low bits are still left
out, and Ah is how many the previous pass left out, 0 on a first pass. Four
kinds of scan follow from that:

- DC first (Ss = Se = 0, Ah = 0): the DC differences as in baseline, shifted
  up by Al. It may interleave all components.
- DC refinement (Ss = 0, Ah > 0): one raw bit per block, the next DC bit down.
- AC first (Ss > 0, Ah = 0): the band's (zeros, size) pairs, shifted by Al,
  one component per scan. An end-of-band code carries a count, 2^r plus r more
  bits, of blocks in a row that have nothing in this band, so one symbol can
  stand for up to 32,767 blocks.
- AC refinement (Ss > 0, Ah > 0): the hard one. Every coefficient already
  non-zero gets one correction bit, which moves it one step of 2^Al away from
  zero. Coefficients that become non-zero only at this precision are sent as
  a run and a sign, and the run counts only the zeros, skipping over (and
  correcting) the non-zero ones on the way. Inside an end-of-band run the
  known coefficients still get their correction bits.

So the decoder no longer turns a scan straight into pixels. Every scan writes
into a store of quantized coefficients per component, in zigzag order, and
only after EOI is each block dequantized, inverse transformed and laid into
its plane. Baseline files go the same way, which also lets them send one
scan per component (each read block by block over the component's own size,
not whole MCUs), something the old decoder refused. The quantization table
is taken when a component is first seen, as libjpeg does.

The memory rule above needed rethinking. A progressive header can ask for
60000x60000 pixels, and its AC scans can then cover the whole picture with a
few end-of-band symbols, never paying a bit per block. So blocks are made only
when a scan writes to one (an unseen block inside an end-of-band run is read
as zeros and left unmade), and at the end every block of each component must
have been reached. A real file always does that, since its DC scan codes every
block with at least one bit, so a header that promises more than the data
holds runs out of bits instead. The test pins both halves: the 60000x60000
header is refused, and a flat picture's file without its DC scans, whose AC
scans are nothing but end-of-band runs, is refused with "the scans never
reach every block". Making blocks inside end-of-band runs, or dropping the
reach check, lets that file decode.

The strongest test is lossless. `jpegtran` rewrites the scans of a file
without touching a coefficient, so every rewritten file must decode to
exactly the bytes of the baseline file it came from, with no tolerance at
all. `scans/` holds a 37x29 picture at 4:2:0 and 4:4:4 and greyscale, each
rewritten with jpegtran's own progressive script (with restart markers every
block too), one baseline scan per component (`per_component.txt`), spectral
selection only (`spectral.txt`), and a deeper script of successive
approximation with three DC passes, two AC bands and refinements down to
Al = 0, with a restart every two blocks (`successive.txt`). The files are made
with, for example, `jpegtran -scans scans/successive.txt -restart 2B -outfile
scans/420_successive.jpg scans/420.jpg`, so the test needs no jpegtran itself.
Pillow's own `progressive=True` files are separate encodes, so those are held
to Pillow's reading within 3 levels, as every other file is. The first
version passed the lossless files on its first run; three breakages (a
refinement bit that ignores the sign, an end-of-band run one block too long,
DC refinement dropped) each fail them.

Reading every scan into a store first costs baseline files a little: 1.11
seconds against 1.01 for the render at quality 75, medians of five runs
alternating the old and new decoder in one process.

### Writing them too

With a decoder that reads progressive files, the encoder can write them, and
the decoder's best test turns into the encoder's: a progressive file holds the
very same quantized coefficients as the baseline one, so Pillow must read ours
as exactly the pixels of our baseline file, and so must our own decoder. Both
do, for every test picture at 4:2:0, 4:4:4 and greyscale.

The scans are spectral selection only (the simplest of libjpeg's options):
every DC coefficient in one interleaved scan, then luma's AC in two bands,
1 to 5 and 6 to 63, then each chroma component's AC 1 to 63. A scan of one
component covers that component's own blocks, not the padding that fills out
the last MCU, which the decoder does not expect. Each scan gets a Huffman table
built for it, because the standard tables have no codes for end-of-band runs,
and those runs are where progressive files save: a band that is empty in a
thousand blocks in a row costs one symbol and ten bits.

On the render at quality 75 that comes to 17,215 bytes against 17,350 for an
optimized baseline file, 0.8 % smaller. Tiny pictures grow instead, since every
scan carries a table of its own. I expected successive approximation, below,
to save more. It does not.

Breakages: coefficient 6 left out of both bands fails 30 checks, scanning the
MCU padding fails 4, and a run size one too big fails 42. Sending the run count
whole instead of less its top bit fails nothing, and is no bug: the bit writer
keeps only the low r bits, and a count of r bits' size always has 2^r on top.

### Successive approximation, which costs bytes

`refine=True` writes libjpeg's default script, `jpeg_simple_progression`: all
DC less its low bit, luma 1 to 5 and 6 to 63 less two bits, chroma 1 to 63
less one, then luma's second bit, then the last bit of everything. A first
scan with Al held back sends each coefficient's magnitude shifted right, sign
kept; DC is shifted arithmetically instead, as the standard says, so -3
becomes -2, not -1. A DC refinement scan is one raw bit a block, with no
Huffman table at all.

AC refinement is the hard part, and follows libjpeg's `encode_mcu_AC_refine`.
In a band some coefficients are already nonzero from earlier scans and some
become nonzero now. Only the new ones get Huffman symbols, a run of zeros and
a size that is always 1, then the sign. The old ones send their next bit
raw, but not where they stand: their bits wait in a buffer and go out right
after the next symbol. That includes an end-of-band run, so the bits of every
block in the run wait until the run is written. libjpeg caps that buffer at
937 bits, so a decoder's stays small, and so does this. A run of sixteen
zeros is only written if a new coefficient follows it in the block; zeros
after the last new one are covered by the end of band.

The check is the progressive one: Pillow and our decoder must read every
refined file as exactly the pixels of the baseline file, for every test
picture at 4:2:0, 4:4:4 and greyscale. On top of that, each file's scans, by
component, band and bits, must equal the scans in Pillow's own progressive
file of the same picture, since Pillow's encoder is libjpeg's.

The size, on the ray tracer's render, optimized tables throughout:

| quality | layout | baseline | five scans | refined | Pillow progressive |
| --- | --- | --- | --- | --- | --- |
| 25 | 4:2:0 | 7,916 | 7,832 | 8,247 | 8,288 |
| 25 | 4:4:4 | 9,377 | 8,851 | 9,888 | 9,936 |
| 50 | 4:2:0 | 12,336 | 12,272 | 12,730 | 12,782 |
| 75 | 4:2:0 | 18,489 | 18,332 | 18,653 | 18,813 |
| 75 | 4:4:4 | 21,297 | 21,091 | 21,896 | 22,128 |
| 90 | 4:2:0 | 30,956 | 30,526 | 30,537 | 31,055 |

Refined files are within 1% of libjpeg's, and always a little
smaller, so the encoding matches. But they are bigger than the five plain
scans everywhere, by up to 12% at quality 25 in 4:4:4, and close to even only
at quality 90. Each refinement scan pays for its own end-of-band runs and
tables, and the raw correction bits do not compress at all. What it buys is
how soon the picture can be shown: after the first five scans every
coefficient has arrived, short only its last bit or two. So `progressive=True`
stays as it was, byte for byte, and the refined script is the option.

Nine breakages fail the test: the sign of a new coefficient inverted, the
buffered bits of an end-of-band run dropped, a block's bits not sent after
its new coefficient, Al ignored in a first AC scan, negative AC values
shifted by floor instead of by magnitude, the wrong DC bit refined, Al
ignored in the first DC scan, and Cb sent before Cr. The ninth, writing a
sixteen-zero symbol where no new coefficient follows, still decodes to the
same pixels and costs only a few bytes, so nothing caught it until a test fed
one band to `refine_band` and checked that it wrote a single end of band.
The first run of these breakages reported every one caught, all on the same
11 checks: the script had started the test with another Python on the PATH,
whose older Pillow cannot write restart markers. Run with the same
interpreter, the counts above are each breakage's own.

### Why it differs from Pillow by a few levels

Three steps round differently. libjpeg's default inverse DCT is in integers
(`JDCT_ISLOW`) and this one is in floats. libjpeg converts colour with integer
tables and this uses the JFIF equations in floats. And libjpeg rounds the
upsampled chroma to whole numbers before converting it, where this keeps the
fractions. On the render at quality 75, the share of the 691,200 values that
come out exactly equal to Pillow's:

| file | exact | 1 off | 2 off | 3 off | PSNR between the two |
| --- | --- | --- | --- | --- | --- |
| greyscale | 99.38% | 0.62% | 0 | 0 | 70.24 dB |
| 4:4:4 | 99.11% | 0.79% | 0.09% | 2 values | 67.49 dB |
| 4:2:2 | 91.50% | 8.40% | 0.10% | 5 values | 58.69 dB |
| 4:2:0 | 86.71% | 13.17% | 0.12% | 9 values | 56.77 dB |

The jump at 4:2:2 is the chroma rounding. To check that, I rounded the
upsampled chroma the way libjpeg's `h2v1_fancy_upsample` does, adding 1 or 2
before dividing by 4, and 4:2:2 went to 685,436 exact out of 691,200, 99.17%,
the same as 4:4:4. I kept the fractions, which are closer to the arithmetic,
and the test allows for the difference instead.

Over all 131 files in the test (127 written by Pillow, 4 by this
encoder), no value is more than 3 levels from
Pillow's, and the lowest PSNR between the two decodings is 51.90 dB (the
colour stripes at quality 100, 4:2:2). The test asks for at most 3 levels
everywhere, at least 57 dB at 4:4:4 and 51 dB with subsampling (each about a
decibel under the lowest measured), within 1 level for greyscale, and exactly
Pillow's values for a flat colour and a flat grey at 4:4:4, where only the DC
value is decoded and both decoders agree to the level.

Upsampling is libjpeg's "fancy" kind, its default: each new chroma sample is
3/4 of the nearer old sample and 1/4 of the next one out, with the edge
sample repeated. Plain replication, each chroma sample copied to its 2x2
square, is simpler, and on the smooth render it still gets 53.74 dB against
Pillow, but it is up to 17 levels off at colour edges, and on the colour
stripes it falls to 17.39 dB. Either way the bound catches it.

libjpeg-turbo only blends when the halved chroma is more than 2 samples wide
(`downsampled_width > 2` in jdsample.c, for 4:2:2 and 4:2:0; 4:4:0 always
blends). A picture 4 pixels wide or less gets its chroma copied instead, in both
directions at 4:2:0. Blending those anyway left a 3x5 picture up to 61 levels
off Pillow. The decoder now copies there too, and the test reads widths 1 to 6
at 4:2:2 and 4:2:0. Moving the cut-off to more than 1 or more than 3 fails it.

Three-component files are YCbCr unless an Adobe APP14 segment says transform
0, which means R, G and B. Pillow writes that with `keep_rgb=True`, and the
test reads two such files.

It is slow: the render takes 1.27 seconds at 4:2:0, 1.47 at 4:4:4 and 0.44 in
greyscale (median of five, alternating, in one process), against about 1.2
milliseconds for Pillow. The inverse DCT skips columns that are all zero.

### Breaking the decoder on purpose

As with the encoder, one breakage at a time on a copy, with the reading tests
run against it:

| breakage | caught by |
| --- | --- |
| zigzag not undone | bound against Pillow (109 files) |
| DC prediction not reset at a restart marker | bound against Pillow, only the 9 restart files |
| byte stuffing not removed | bound against Pillow; "ends in the middle of a block" on clean files |
| chroma taken from the next MCU's block | bound against Pillow (69 files) |
| IDCT transposed | bound against Pillow, greyscale too |
| Cr to red 1.42, not 1.402 | bound against Pillow (53 files); flat colour exact |
| Cb to green 0.334136, not 0.344136 | bound against Pillow (23 files); flat colour exact |
| blending chroma 2 samples wide or less | the tiny pictures at widths 1 to 4 |
| replication, not fancy upsampling | bound against Pillow at 4:2:2 and 4:2:0 (47 files) |
| fancy upsampling with the neighbours swapped | bound against Pillow (47 files) |
| negative values not extended | bound against Pillow, every file |
| ZRL counting 15 zeros | bound against Pillow (42 files) |
| no level shift | bound against Pillow, every file |
| inverse DCT output not clamped | bound against Pillow (42 files) |
| canonical codes not shifted between lengths | "matches nothing" on every file |
| Huffman overflow check removed | the DHT with three one-bit codes (by its message) |
| 256-code limit removed | the DHT with 257 codes (by its message) |
| end-of-data check removed | at first nothing; then all 148 cut scans with EOI kept |
| DC and AC size limits removed | at first nothing; then the two hand-built tiny files |
| restart marker order not checked | restart markers out of order |
| DRI ignored | every restart file refused |
| SOI not checked | missing SOI (by its message) |
| unknown markers skipped | unknown marker 0xFFF7 |
| refinement bit that ignores the sign | the lossless progressive files |
| end-of-band run one block too long | the lossless progressive files |
| DC refinement bit dropped | the lossless progressive files |
| blocks made inside end-of-band runs | a flat picture without its DC scans |
| check that the scans reach every block removed | a flat picture without its DC scans |
| precision not checked | 12-bit precision decoded |
| a lone component keeps its 2x2 factors | greyscale marked 2x2 against Pillow and against itself |
| chroma size rounded down, not up | 17x9 and 33x21 at 4:2:2 and 4:2:0 |
| SOF width and height swapped | sizes against Pillow |
| fill bytes before a marker not skipped | at first nothing; then fill bytes before RST1 |
| Adobe transform ignored | the two `keep_rgb` files |
| `-d` ignored on the command line | command line checks |
| a broken file raising past the command line | command line on a broken file |

Three breakages passed at first, and each one was a hole in the tests, not in
the code. The end check is the story above. The size limits were never
reached by any real file, so the test now builds two 8x8 files by hand, with
one code per table and the bits written out, that use a DC difference of size
12 and an AC value of size 11. The same builder makes a valid file by hand: DC
size 3, bits 101, so DC 5, which is 5/8 over 128 and rounds to 129 in every
pixel, and Pillow agrees. Fill bytes were handled twice over, by the scan
reader and by the marker loop, so removing one made no difference until a
fill byte sat in front of a restart marker, inside the scan.

Some catches are only by the error message. With the Huffman overflow check
removed, a table with three one-bit codes is still refused, but later and for
a wrong reason ("more than 64 coefficients"): assigning to a slice past the
end of a Python list grows the list instead of failing, so the bad table was
built without complaint. That is why the refusal checks look at the reason,
not only at the exception type.

## EXIF orientation

A phone held sideways does not turn its pixels. It stores them as the sensor
saw them and writes a tag, 0x0112 in the first IFD of an APP1 "Exif" segment,
saying how to show them. The eight values are the eight ways to lay a
rectangle down: 1 as stored, 2 mirrored, 3 turned half way, 4 upside down
mirrored, and 5 to 8 the same four with rows and columns swapped first. That
gives the whole of `turn_upright`: transpose if the value is 5 or more, then
`(value - 1) % 4` says whether to mirror left to right, top to bottom, both or
neither. 6, the usual phone portrait, comes out as transpose then mirror, which
is a quarter turn clockwise.

The EXIF block is a small TIFF file: two bytes of byte order ("II" little
endian, "MM" big), 42, and the offset of the first IFD, counted from the start
of the TIFF header, not from the segment. Each IFD entry is 12 bytes: tag,
type, count and a value that fits in 4 bytes or the offset to one that does
not. Orientation is type 3, a SHORT, in the first two of those bytes.

`decode` leaves the pixels as stored unless `upright=True`, as `Image.open`
does; `-d` writes a PNG, which has no such tag, so it always turns them. A
broken EXIF segment is not a broken picture, so a bad byte order, a short
IFD, a value outside 1 to 8 or a tag of the wrong type all count as 1 rather
than raising. Only the first Exif segment counts.

The test has Pillow write all eight values, then builds EXIF by hand in both
byte orders, with the tag second in its IFD and with the IFD not straight after
the header, and compares our upright pixels with `ImageOps.exif_transpose` of
Pillow's decoding. Twelve breakages, each caught; two (the IFD offset taken as
8, and `-d` writing the stored pixels) passed until those last two cases were
added, because Pillow always puts its IFD at byte 8.

## What it does not do

The encoder writes no EXIF. The decoder refuses
lossless, hierarchical and 12-bit files (8-bit extended SOF1 files are read, and so are arithmetic coded ones).
It ignores ICC profiles.

## 16-bit PNGs

Pillow reads a 16-bit grey PNG as mode I;16, and converting that straight to RGB clips every sample above 255, so almost the whole picture came out white. `open_rgb` now scales those down to 8 bits first, keeping the high byte as libpng's strip_16 does. 16-bit colour PNGs were never affected, since Pillow already scales them on loading.

The test writes a 16-bit grey PNG by hand, a ramp whose 256 samples are i times 257, so each must come out as exactly i, and then sends it through the command line at quality 100 and checks the JPEG's grey values within 4. Two breakages fail it: skipping the scaling, and dividing by 255 instead of 256.

## 16-bit quantization tables

A DQT segment may say its tables are 16 bits wide (the high nibble of the
first byte is 1), and an 8-bit picture can use them: Pillow writes them when
any divisor passes 255, for instance with `qtables=`. The decoder used to
refuse these as if they were 12-bit files. It now reads 128 bytes per table,
big-endian, and refuses a zero divisor, which would divide by nothing.

The test has Pillow save a gradient with divisors from 300 up, checks the file
holds a 16-bit DQT, and compares our pixels with Pillow's (within 3, at least
51 dB). Two breakages fail it: reading only 64 bytes per table, and reading
the 16-bit values little-endian.

## CMYK

Print work and stock photos often come as CMYK, four components: cyan, magenta,
yellow and black ink. The decoder used to refuse them. Two conventions decide
the pixels. Adobe's tools store each ink inverted, 255 for none, and every
reader assumes so; Pillow does even when the Adobe marker is gone, and so does
this decoder. Then ink darkens by multiplying, R = (255 - C) * (255 - K) / 255,
which is how Pillow converts CMYK to RGB. No colour profile is applied, so print
colours look as they do in Pillow, not as in Photoshop.

The test can't use Pillow's own RGB to CMYK conversion as its picture, since
that sets K to 0 everywhere and an adding formula then gives the same answer.
It merges the render's three channels with its lightness, flipped, as K. Saved
by Pillow at 4:4:4, 4:2:0 and progressive, with and without the Adobe marker,
each decodes within 1 of Pillow. Five breakages fail it: no inversion, ink
added instead of multiplied, the wrong channel as K, rounding down, and YCCK
read as plain CMYK instead of refused.

## YCCK

Photoshop saves CMYK as YCCK, Adobe transform 2: it treats the stored C, M and
Y as if they were R, G and B and turns them into YCbCr, which compresses better,
and leaves K alone. The decoder refused these. libjpeg reads them back with the
ordinary YCbCr to RGB equations and takes each result from 255, which gives the
stored CMYK samples, and from there the CMYK path above runs unchanged. The
equations now live in `from_ycc`, shared by both.

Pillow cannot write YCCK, so the test takes its CMYK files at 4:4:4, 4:2:0 and
progressive and sets the Adobe transform byte to 2. Pillow, through libjpeg,
then reads the same bytes as YCCK, and ours must match it within 2: libjpeg's
colour conversion is fixed point and ours is floating point. Leaving out the
subtraction from 255 puts it 208 away, and reading the file as plain CMYK is
checked for separately.

## Arithmetic coding

The standard has two ways to pack the coefficients. Huffman coding, which
everyone uses, gives each symbol a whole number of bits. Arithmetic coding
(Annex D) codes one yes-or-no decision at a time, each against a probability
it learns as it goes, so a decision that is nearly always "no" costs a small
fraction of a bit. From the same coefficients, libjpeg-turbo's 227x149
`testorig.jpg` is 5,770 bytes with the standard Huffman tables, 5,463 with
tables made for it (`jpegtran -optimize`), and 5,153 arithmetic coded, 6%
smaller again. It was patented when JPEG was new, so libjpeg left it out
until 2009, and most programs still cannot read it. libjpeg-turbo can.

The decoder keeps two numbers, A (the size of the current interval) and C
(where the data falls in it), and reads a byte at a time into C. For each
decision it looks up Qe, the estimated chance of the less probable symbol,
from the state of the decision's bin. Each bin is one byte: a state number 0
to 113, and which symbol is more probable. The interval is split into a part
of size Qe and the rest; which part C falls in is the answer, and the bin
moves to the next state of Table D.2, more sure after the probable symbol and
less after the other, swapping which one is probable at the states marked so.
When A falls below half, both are doubled until it is not. That is all of
`Arith.bit`, written as libjpeg's `arith_decode` is, including its start: C
is read two bytes ahead before the first decision, and past the end of the
data the reader takes zeros, which the standard allows, so a marker may come
before the last decisions are made.

What makes it JPEG is which bin each decision uses (Annex F). A DC difference
asks "zero?", "negative?", then "is the size over 1, 2, 4, ..." in a row of
bins, then each lower bit; the first bins depend on how big the last
difference was, sorted by DAC's limits L and U. An AC coefficient asks "end
of block?" and "zero?" in bins of its own position, so the coder learns that
high frequencies are mostly zero; signs use a fixed half-and-half bin (state
113, which is libjpeg's, not the table's); sizes use one of two rows of bins,
split at DAC's K. Progressive scans use the same questions, and refinement
scans ask "one more bit?" of each known coefficient and "new one here?" of
the others, with "end of band?" only past the last coefficient known before,
since before it the answer is always no. There are no end-of-band runs: an
end of block costs so little that there is nothing to save. Every restart
marker sets the bins back to state 0, as the DC predictions are.

The 114 states were typed from Table D.2 and then compared with
libjpeg-turbo's `jaricom.c` entry by entry, since one picture never visits
all of them. The test is lossless like the progressive one: `scans/` holds
`jpegtran -arithmetic` versions of its pictures, sequential, with restarts,
spectral selection, successive approximation, one scan per component, 4:4:0
and greyscale, made by libjpeg-turbo 2.1.1 (`jpegtran -arithmetic -scans
scans/successive.txt -restart 2B -outfile scans/420_arith_successive.jpg
scans/420.jpg`), and each must decode to exactly the pixels of its source.
The first version did, on its first run. jpegtran writes DAC even when it
holds the values a reader assumes anyway, so each file is also read with
every DAC segment taken out, which is the only thing that tests the
defaults. Bad DAC entries are refused, and 200 bit-flipped files are either
read or refused with `ValueError`.

Sixteen breakages were tried and fifteen fail the test: a Qe value one off,
the exchange inverted, the switch ignored, the wrong next state, one start
byte instead of two, an adaptive sign bin, the large DC context, one row of
magnitude bins, refinement's end-of-block asked everywhere or its last known
coefficient found over the whole block, both DAC defaults, a first AC pass not
scaled, a DC refinement bit in the wrong place, and a DAC table id over 3.
The one that passed reads a magnitude's lower bits one bin lower. That moves
every such bin onto a neighbour nothing else uses, so the decoder is the same
decoder with its bins renamed, and no file could tell, short of coefficients
near 2^14. A noisy picture at quality 95 (`scans/noise.jpg`, with arithmetic
twins) was added to make sure, and confirmed it.

libjpeg-turbo's own `testimgari.jpg` is no use as a lossless check: it was
compressed from the picture separately, not transcoded from `testorig.jpg`,
and Pillow too reads the two up to 17 levels apart. Read by this decoder and
by Pillow it differs by at most 3 levels, the same as any Huffman file does
(see "Why it differs from Pillow by a few levels").

## RGB or YCbCr, the way libjpeg guesses

A JPEG with three components does not say outright what they are. libjpeg
(`default_decompress_parms` in `jdapimin.c`) guesses in this order: a JFIF
segment means YCbCr, whatever else the file says; failing that, an Adobe
segment's transform byte decides, 0 for RGB and 1 for YCbCr; failing both,
components numbered 1, 2 and 3 are YCbCr, components named `R`, `G` and `B`
(82, 71, 66) are RGB, and anything else is YCbCr. The decoder used to look at
the Adobe segment alone, so a file with no segments and R, G, B ids came out
in the wrong colours, and so did one with both JFIF and an Adobe transform
of 0, which libjpeg reads as YCbCr. It now follows the same order.

The test starts from Pillow's `keep_rgb=True` files, which carry an Adobe
segment with transform 0 and ids R, G and B, and makes four variants: the
Adobe segment taken out, a JFIF segment put in front, both, and the
transform byte set to 1. A plain 4:4:4 file with its JFIF segment taken out
is the fifth. The expected pixels are Pillow's own decoding of each modified
file, so libjpeg decides each case, not this code. A wrong guess is off by
more than 140 levels, against the usual 3.

Eight breakages were tried and all eight fail the test: JFIF never noticed,
JFIF left out of the guess, the ids compared in the wrong order, never
compared (the old code), always taken as RGB, an Adobe transform of 1
overridden by the ids, JFIF matched on the wrong tag, and JFIF winning only
when there is no Adobe segment.

## Reading the quality back out of a file

A JPEG does not record the quality it was saved at, but libjpeg's tables give
it away. Every IJG-style encoder, libjpeg and Pillow and this file among them,
makes its quantization tables by scaling the two printed in the standard by a
factor worked out from the quality. So `-i` tries all 100 qualities, scales the
standard tables the same way, and keeps the one nearest the file's own: the sum
of the differences, over the luma table and the chroma one if there is one. A
difference of zero means the file was saved at that quality. Anything else is
reported as the nearest, but not its tables: a camera or Photoshop writes
tables of its own. The file stores its tables in zigzag order, so ours are put
in that order before comparing.

Some qualities give identical tables, near 100 and at the low end where 5000/q
rounds the same way, and the file cannot tell them apart. The highest of them
is reported.

The check saves a picture through Pillow, which is libjpeg, at every quality
from 1 to 100, in colour and in grey, and the answer must be that quality or
one whose tables Pillow reads back the same. A file mixing quality 80's luma
table with quality 30's chroma, and one with flat tables, must not be called
exact. Pillow scales custom tables by the quality when one is given, which hid
both from the first version of the check: they are now saved without one.

Five breakages: ignoring zigzag order, ignoring the chroma table, reading only
the first DQT segment, calling every match exact, and the command line saying
"quality" for a near miss. Each fails the check. Ignoring chroma and reading only the
first segment were missed until the mixed file was saved as given.

## Bad flags on the command line

`encode()` checks its arguments and raises `ValueError` with a plain reason,
but the command line never caught it, so `-q 0`, `--refine` without
`--progressive` or `--restart 70000` ended in a traceback with the reason on
its last line. So did `-q x`, and a missing input file in either direction.
The encode path and the `-d` path now catch `OSError` and `ValueError` and
print `FILE: reason`, and `-q` and `--restart` read their numbers through one
helper that names the flag when the value is not a whole number.
`test_jpeg.py` runs six such commands and expects exit code 1, the reason, and
no traceback; all six fail on the old code.

Three more holes of the same kind came later. A bare `-o` at the end of the
line indexed past the arguments; it now says `-o needs a file name after it`.
An output that cannot be written (a folder that does not exist, say) raised
from `open` or from Pillow's `save`; both writes now print `OUT: reason`.
And `-i` on a PNG said "no quantization table before the first scan", which
is true but hides the real problem, so `quality()` checks for SOI first and
says "not a JPEG", the same words `decode()` uses. Four more commands in the
test cover these, and all four fail on the old code.

## 4:1:1 and other ratios past 2x

The decoder refused any component sampled at more than twice the chroma, so 4:1:1 files (DV video stills and some older cameras, four luma blocks across to one of each chroma) would not open. libjpeg blends only at exactly 2x; for any other whole ratio it repeats each chroma sample (`int_upsample` in jdsample.c), in both directions at once. This does the same, and factors 1 to 4 are taken as T.81 allows, as long as each divides the largest.

Pillow reads these files but cannot write them, so the test builds them from jpeg.py's own encoder parts: four luma blocks then one Cb and one Cr per MCU, chroma the mean of four samples. 4:1:1, 1x4 and 4x2 each decode within 3 levels of Pillow on three pictures, noise among them.

## Fitting a byte budget

`--size BYTES` asks for a file size instead of a quality. Size grows with
quality, so halving the range 1 to 100 finds the highest quality that fits in
seven encodes rather than a hundred. On the ray tracer's render that is about
35 seconds, against 2.7 for one encode; the search is the whole cost, so there
was no reason to be clever about it.

Size only nearly always grows with quality. Rounding in the scaled tables can
make quality q+1 a byte or two smaller than q, and then halving can settle one
step below the true best. The test checks the answer against all hundred
qualities for several budgets, not against the search's own steps, so a search
that settled for any fitting quality fails it. A budget smaller than quality 1
is refused with a reason, and `-q` with `--size` is refused, since one of them
would be ignored.

## The summary line

The line printed after a file is written said `4:2:0` for every picture that was not `--444`, so a `--grey` file, which has no chroma at all, was reported as 4:2:0, and `--progressive` was not mentioned. It now says `greyscale`, `4:4:4` or `4:2:0`, then `progressive` and `optimized tables` when those were asked for.

The test writes a `--grey --progressive` file from the command line, has Pillow open it (mode `L`, progressive flag set), and then checks the words. Putting the old `4:2:0` back for grey, or dropping the word progressive, each fail it.

## Transparent PNGs

JPEG has no alpha. `open_rgb` used to hand the image to Pillow's `convert("RGB")`, which throws the alpha away and keeps the colour underneath, and for most logos and screenshots that is black, so a transparent background came out as a black one. Any image with an alpha channel (RGBA, LA, PA) or a palette with a transparent index is now composited over white first, as ImageMagick's `-background white -alpha remove` does.

The test builds a 16 by 16 RGBA picture with an opaque black half, a half transparent black corner and a fully transparent rest, and expects exactly (0, 0, 0), (127, 127, 127) and (255, 255, 255), then sends it through the command line at quality 100. An LA image and a palette image with a transparent index must also come out white. Skipping the flattening for palettes, laying it over black, and leaving out the alpha modes each fail it.
