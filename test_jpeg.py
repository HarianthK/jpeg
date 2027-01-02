# Run: python test_jpeg.py. Every file we write is decoded by Pillow, never by this project,
# and decode() is measured against Pillow's decoding of files Pillow wrote.
import hashlib
import heapq
import io
import math
import os
import random
import struct
import subprocess
import sys
import threading
import zlib

from PIL import Image, JpegImagePlugin

import jpeg

RENDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "trace-rays", "render.png")


def make(width, height, pixel):
    return Image.frombytes("RGB", (width, height), bytes(c for y in range(height) for x in range(width) for c in pixel(x, y)))


rng = random.Random(7)
noise = [[tuple(rng.randrange(256) for _ in range(3)) for _ in range(17)] for _ in range(9)]
IMAGES = {
    "flat colour 40x24": make(40, 24, lambda x, y: (200, 100, 50)),
    "gradient 64x48": make(64, 48, lambda x, y: (x * 4, y * 5, 128)),
    # Black strokes on white, like large type: hard edges in luma only.
    "text-like 64x64": make(64, 64, lambda x, y: (0, 0, 0) if (x % 12 < 3 and y % 20 < 15) or (y % 20 in (0, 1, 7) and x % 24 < 12) else (255, 255, 255)),
    # Saturated stripes three pixels wide, so every chroma 2x2 square straddles a different edge.
    "colour stripes 48x32": make(48, 32, lambda x, y: [(230, 20, 20), (20, 20, 230), (20, 200, 20)][(x // 3 + y // 8) % 3]),
    "noise 17x9": make(17, 9, lambda x, y: noise[y][x]),
    # The pattern with the largest AC amplitude there is, about 1,020 at (4, 4); DOCS.md has why it fits.
    "worst block 16x16": make(16, 16, lambda x, y: (255,) * 3 if ((x + 1) // 2 + (y + 1) // 2) % 2 else (0,) * 3),
    "gradient 33x21": make(33, 21, lambda x, y: (x * 7, 255 - y * 12, (x * y) % 256)),
}
if os.path.exists(RENDER):
    IMAGES["trace-rays render 640x360"] = Image.open(RENDER).convert("RGB")
else:
    print("trace-rays render.png not found, skipped it")

failures = 0


def check(ok, message):
    global failures
    if not ok:
        print("FAIL", message)
        failures += 1


def psnr(a, b):
    mse = sum((x - y) ** 2 for x, y in zip(a, b)) / len(a)
    return math.inf if mse == 0 else 10 * math.log10(255 ** 2 / mse)


def theirs_decode(data):
    image = Image.open(io.BytesIO(data))
    image.load()
    return image


# Quality scaling, worked by hand from the IJG formula: 75 halves the table, 25 doubles it.
luma, chroma = jpeg.quant_tables(50)
check(luma == jpeg.LUMA_Q and chroma == jpeg.CHROMA_Q, "quality 50 is not the printed table")
check(jpeg.quant_tables(75)[0][:8] == [8, 6, 5, 8, 12, 20, 26, 31], "quality 75, first luma row")
check(jpeg.quant_tables(25)[0][:4] == [32, 22, 20, 32], "quality 25, first luma row")
check(jpeg.quant_tables(10)[1][0] == 85 and jpeg.quant_tables(10)[1][63] == 255, "quality 10 chroma, or the 255 cap")
check(jpeg.quant_tables(100) == [[1] * 64, [1] * 64], "quality 100 is not all ones")
check(set(jpeg.quant_tables(1)[0]) == {255}, "quality 1 is not all 255")
for bad in (0, 101):
    try:
        jpeg.quant_tables(bad)
        check(False, f"quality {bad} was accepted")
    except ValueError:
        pass
    except Exception as e:
        check(False, f"quality {bad} crashed with {e!r} instead of refusing")

# Zigzag, built a different way: walk the anti-diagonals, alternating direction.
walk = []
for s in range(15):
    cells = [(r, s - r) for r in range(8) if 0 <= s - r < 8]
    walk += [8 * r + c for r, c in (cells if s % 2 else cells[::-1])]
check(jpeg.ZIGZAG == walk, f"zigzag differs from the diagonal walk at {[i for i in range(64) if jpeg.ZIGZAG[i] != walk[i]][:3]}")

# Size classes and their bits, by hand (F.1.2.1): negative values are sent as v - 1.
for v, want in ((0, (0, 0)), (1, (1, 0b1)), (-1, (1, 0b0)), (5, (3, 0b101)), (-5, (3, 0b010)),
                (1023, (10, 1023)), (-2047, (11, 0))):
    check(jpeg.category(v) == want, f"category({v}) = {jpeg.category(v)}, want {want}")


def as_bits(code):
    return format(code[0], f"0{code[1]}b")


# Every run/size pair a block can need is in each AC table exactly once, plus EOB and ZRL.
wanted = sorted([0x00, 0xF0] + [(r << 4) | s for r in range(16) for s in range(1, 11)])
for name, table in (("luma", jpeg.AC_LUMA), ("chroma", jpeg.AC_CHROMA)):
    check(sorted(table[1]) == wanted and sum(table[0]) == 162, f"AC {name} table is missing or repeats a symbol")

# Codes printed in Annex K, tables K.3, K.4 and K.5, copied from the standard, not computed.
dc_l = jpeg.huffman_codes(jpeg.DC_LUMA)
check([as_bits(dc_l[s]) for s in (0, 1, 5, 6, 11)] == ["00", "010", "110", "1110", "111111110"], "DC luma codes")
dc_c = jpeg.huffman_codes(jpeg.DC_CHROMA)
check([as_bits(dc_c[s]) for s in (0, 1, 2, 3, 11)] == ["00", "01", "10", "110", "11111111110"], "DC chroma codes")
ac_l = jpeg.huffman_codes(jpeg.AC_LUMA)
check({s: as_bits(ac_l[s]) for s in (0x00, 0x01, 0x02, 0x03, 0x05, 0x11, 0xF0, 0xFA)} ==
      {0x00: "1010", 0x01: "00", 0x02: "01", 0x03: "100", 0x05: "11010", 0x11: "1100",
       0xF0: "11111111001", 0xFA: "1111111111111110"}, "AC luma codes")


def huffman_cost(counts):
    # Plain Huffman with a heap, no length limit: the total bits is the sum of every merged weight.
    heap, cost = [c for c in counts if c], 0
    heapq.heapify(heap)
    while len(heap) > 1:
        merged = heapq.heappop(heap) + heapq.heappop(heap)
        cost += merged
        heapq.heappush(heap, merged)
    return cost


def huffman_depth(counts):
    # The longest code plain Huffman gives, to show a distribution really needs the 16-bit limit.
    heap = [(c, 0) for c in counts if c]
    heapq.heapify(heap)
    while len(heap) > 1:
        (a, da), (b, db) = heapq.heappop(heap), heapq.heappop(heap)
        heapq.heappush(heap, (a + b, max(da, db) + 1))
    return heap[0][1]


def check_built(name, counts):
    # The rules of K.2, checked from BITS and the code strings, not by rebuilding. The build runs
    # in a thread with a time limit, so one that crashes or loops forever is reported, not fatal.
    result = []
    worker = threading.Thread(target=lambda: result.append(jpeg.build_table(counts + [0] * (256 - len(counts)))), daemon=True)
    worker.start()
    worker.join(10)
    if not result:
        check(False, f"{name}: build_table crashed or did not finish")
        return [0] * 16, b"", math.inf
    bits, values = result[0]
    used = [i for i, c in enumerate(counts) if c]
    check(len(bits) == 16 and sum(bits) == len(values) and sorted(values) == used, f"{name}: symbols {list(values)}, BITS {bits}")
    longest = max(i + 1 for i in range(16) if bits[i])
    # Complete except one slot: the lengths fill the code space but for one code of the longest length.
    check(sum(n << (16 - (i + 1)) for i, n in enumerate(bits)) == (1 << 16) - (1 << (16 - longest)), f"{name}: Kraft sum, BITS {bits}")
    codes = {s: as_bits(c) for s, c in jpeg.huffman_codes((bits, values)).items()}
    check(all(set(c) != {"1"} for c in codes.values()), f"{name}: an all-ones code")
    check(not any(a != b and b.startswith(a) for a in codes.values() for b in codes.values()), f"{name}: not prefix free")
    cost = sum(counts[s] * len(c) for s, c in codes.items())
    return bits, values, cost


# One table by hand. Counts 4, 2, 1 plus the dummy's 1: the dummy and C merge (2), then that and
# B (4), then that and A. So A is 0, B 10, C 110, and 111 is the dummy's, left unused.
bits, values, _ = check_built("hand table", [4, 2, 1])
check(bits == [1, 1, 1] + [0] * 13 and values == bytes([0, 1, 2]), f"hand table: BITS {bits}, values {list(values)}")
# One symbol alone still gets a one-bit code, 0, because the dummy takes 1.
bits, values, _ = check_built("one symbol", [0, 0, 0, 9])
check(bits == [1] + [0] * 15 and values == b"", f"one symbol: BITS {bits}")
# Fibonacci counts from 2, 3: with the dummy's 1, each merge swallows the last, 30 bits deep.
fib = [2, 3]
while len(fib) < 30:
    fib.append(fib[-1] + fib[-2])
check(huffman_depth(fib + [1]) > 16, "the Fibonacci counts do not need the length limit")
_, _, cost = check_built("Fibonacci counts", fib)
check(cost >= huffman_cost(fib), "Fibonacci table beats Huffman, which cannot be")
# With no limit needed, the table costs no less than Huffman and no more than Huffman with the dummy.
for n in (2, 5, 40, 162):
    counts = [rng.randrange(1, 1000) for _ in range(n)]
    _, _, cost = check_built(f"{n} random counts", counts)
    check(huffman_cost(counts) <= cost <= huffman_cost(counts + [1]), f"{n} random counts: {cost} bits is not Huffman's")

# Byte stuffing and the padding of the last byte with ones.
w = jpeg.BitWriter()
w.write(0xFF, 8)
w.write(0x01, 8)
w.write(0b101, 3)
w.flush()
check(bytes(w.out) == b"\xff\x00\x01\xbf", f"stuffing or padding: {bytes(w.out).hex()}")

# One block coded by hand: DC up by 1, then 1, -1 after one zero, 16 zeros, 1, then end of block.
zz = [11, 1, 0, -1] + [0] * 16 + [1] + [0] * 43
w = jpeg.BitWriter()
check(jpeg.encode_block(w, zz, 10, dc_l, ac_l) == 11, "encode_block does not return the DC it sent")
w.flush()
by_hand = "010" + "1" + "00" + "1" + "1100" + "0" + "11111111001" + "00" + "1" + "1010"
by_hand += "1" * (-len(by_hand) % 8)
check(bytes(w.out) == int(by_hand, 2).to_bytes(len(by_hand) // 8, "big"), f"hand-coded block: {bytes(w.out).hex()}")

# Colour: JFIF's equations by hand for white, black and red, then Pillow's own conversion.
for rgb, want in (((255, 255, 255), (255, 128, 128)), ((0, 0, 0), (0, 128, 128)),
                  ((255, 0, 0), (76.245, 84.972, 255.5))):
    got = jpeg.ycbcr(*rgb)
    check(all(abs(g - x) < 0.01 for g, x in zip(got, want)), f"ycbcr{rgb} = {got}")
sample = IMAGES["gradient 33x21"]
pillow_ycc = sample.convert("YCbCr").tobytes()
ours_ycc = [v for i in range(0, len(pillow_ycc), 3) for v in jpeg.ycbcr(*sample.tobytes()[i:i + 3])]
check(max(abs(a - b) for a, b in zip(pillow_ycc, ours_ycc)) <= 1, "ycbcr is more than 1 away from Pillow's")


def textbook(block):
    # The DCT straight from A.3.3, four nested sums, no matrices.
    c = [1 / math.sqrt(2)] + [1] * 7
    return [c[u] * c[v] / 4 * sum(block[8 * y + x] * math.cos((2 * x + 1) * u * math.pi / 16) * math.cos((2 * y + 1) * v * math.pi / 16)
                                  for y in range(8) for x in range(8)) for v in range(8) for u in range(8)]


# A flat block of 127 has DC 8 * 127 and nothing else; one horizontal cosine has only (0, 1),
# which by hand is 1/4 * 1/sqrt(2) * 100 * 8 rows * 4 = 565.685.
f = jpeg.fdct([127] * 64)
check(abs(f[0] - 1016) < 1e-9 and max(map(abs, f[1:])) < 1e-9, "flat block DCT")
f = jpeg.fdct([100 * math.cos((2 * x + 1) * math.pi / 16) for y in range(8) for x in range(8)])
check(abs(f[1] - 565.685) < 0.001 and max(abs(v) for i, v in enumerate(f) if i != 1) < 1e-9, "cosine block DCT")
for _ in range(5):
    block = [rng.uniform(-128, 127) for _ in range(64)]
    check(max(abs(a - b) for a, b in zip(jpeg.fdct(block), textbook(block))) < 1e-9, "DCT differs from the textbook formula")
# Quantizing by hand with the printed luma table: DC 800 / 16 = 50, then the two cosines,
# 565.685 / 11 = 51.4 across and 565.685 / 12 = 47.1 down, in zigzag places 1 and 2.
waves = [100 + 100 * math.cos((2 * x + 1) * math.pi / 16) + 100 * math.cos((2 * y + 1) * math.pi / 16) for y in range(8) for x in range(8)]
check(jpeg.coefficients(waves, jpeg.LUMA_Q) == [50, 51, 47] + [0] * 61, "hand-quantized block")
# Halves round away from zero, as in libjpeg: 8 * -5 / 16 is -2.5, which must become -3, not -2.
check(jpeg.coefficients([-5] * 64, [16] * 64)[:2] == [-3, 0], "-2.5 did not round to -3")


# Now whole files, each decoded by Pillow, measured against the pixels and against Pillow's
# own encoder at the same quality and subsampling.
QUALITIES = (10, 25, 50, 75, 90, 100)
rows, sizes = [], []
default_files = hashlib.sha256()
for label, image in IMAGES.items():
    pixels = image.tobytes()
    big = image.width * image.height > 10000
    for subsample in (True, False):
        scores = []
        for quality in ((25, 50, 75, 90) if big else QUALITIES):
            data = jpeg.encode(pixels, image.width, image.height, quality, subsample)
            if not label.startswith("trace-rays"):  # that one is another repo's file, and changes
                default_files.update(data)
            where = f"{label}, q{quality}, {'4:2:0' if subsample else '4:4:4'}"
            try:
                ours = theirs_decode(data)
            except OSError as e:
                check(False, f"{where}: Pillow could not read it: {e}")
                continue
            check(ours.size == image.size and ours.mode == "RGB", f"{where}: Pillow read {ours.size} {ours.mode}")
            check(JpegImagePlugin.get_sampling(ours) == (2 if subsample else 0), f"{where}: Pillow sees the wrong sampling")
            buf = io.BytesIO()
            image.save(buf, "JPEG", quality=quality, subsampling=2 if subsample else 0)
            pil = theirs_decode(buf.getvalue())
            # Same tables as libjpeg's at every quality: checks the scaling and the DQT's zigzag order.
            check(ours.quantization == pil.quantization, f"{where}: quantization tables differ from Pillow's")
            mine, other = psnr(pixels, ours.tobytes()), psnr(pixels, pil.tobytes())
            scores.append(mine)
            if "flat" in label:
                # A flat colour is one DC value per block, so it is exact once the DC step is small enough.
                worst = max(abs(a - b) for a, b in zip(pixels, ours.tobytes()))
                check(worst <= max(abs(a - b) for a, b in zip(pixels, pil.tobytes())), f"{where}: {worst} off, more than Pillow")
                check(quality < 75 or worst == 0, f"{where}: a flat colour came back {worst} off")
            else:
                # At 100 both are within one level nearly everywhere; DOCS.md has why ours is a little further.
                check(mine >= other - (0.3 if quality < 100 else 3.5), f"{where}: PSNR {mine:.2f} dB, Pillow's {other:.2f} dB")
                check(len(data) < 1.05 * len(buf.getvalue()) + 40, f"{where}: {len(data)} bytes, Pillow's {len(buf.getvalue())}")
            rows.append((label, quality, subsample, len(data), len(buf.getvalue()), mine, other))
            # Optimized tables change only the coding, so Pillow must decode exactly the same pixels.
            try:
                tuned = jpeg.encode(pixels, image.width, image.height, quality, subsample, optimize=True)
                same = theirs_decode(tuned).tobytes() == ours.tobytes()
            except Exception as e:
                check(False, f"{where}, optimized: {e!r}")
                continue
            check(same, f"{where}: optimized tables decode to different pixels")
            check(len(tuned) < len(data), f"{where}: optimized {len(tuned)} bytes, standard {len(data)}")
            buf = io.BytesIO()
            image.save(buf, "JPEG", quality=quality, subsampling=2 if subsample else 0, optimize=True)
            check(len(tuned) <= len(buf.getvalue()) + 40, f"{where}: optimized {len(tuned)} bytes, Pillow's {len(buf.getvalue())}")
            sizes.append((label, quality, subsample, len(data), len(tuned), len(buf.getvalue())))
        # Not for one-coefficient pictures: their error depends on where they fall between steps.
        if "flat" not in label and "worst" not in label:
            check(all(a < b for a, b in zip(scores, scores[1:])), f"{label}: PSNR does not rise with quality: {scores}")

# Without --optimize every file is byte for byte what the encoder wrote before the option existed.
check(default_files.hexdigest() == "9e22cdf411e46f0ed3d125ac7da5b36f7a7e294e4acbb86c39121d051085f3c0",
      "default output changed")
print(f"{'image':26} {'q':>3} {'sub':5} {'ours':>7} {'Pillow':>7} {'ours dB':>8} {'Pillow dB':>9}")
for label, quality, subsample, mine, other, p1, p2 in rows:
    print(f"{label:26} {quality:>3} {'4:2:0' if subsample else '4:4:4':5} {mine:>7} {other:>7} {p1:>8.2f} {p2:>9.2f}")
print(f"{'image':26} {'q':>3} {'sub':5} {'standard':>8} {'optimized':>9} {'Pillow optimized':>16}")
for label, quality, subsample, standard, tuned, pil in sizes:
    print(f"{label:26} {quality:>3} {'4:2:0' if subsample else '4:4:4':5} {standard:>8} {tuned:>9} {pil:>16}")

# Bad input is refused, not encoded into a broken file.
for args in ((b"\0" * 5, 1, 2), (b"", 0, 0), (b"\0" * 3, 1, 1, 0)):
    try:
        jpeg.encode(*args)
        check(False, f"encode accepted {args[1:]}")
    except ValueError:
        pass
    except Exception as e:
        check(False, f"encode{args[1:]} crashed with {e!r} instead of refusing")

# The command line: -q and --444 must reach the file, as Pillow reads it.
IMAGES["noise 17x9"].save("t-in.png")
try:
    run = subprocess.run([sys.executable, jpeg.__file__, "t-in.png", "-o", "t-out.jpg", "-q", "40", "--444"],
                         capture_output=True, text=True)
    check(run.returncode == 0 and "quality 40" in run.stdout, f"command line: {run}")
    written = theirs_decode(open("t-out.jpg", "rb").read())
    check(written.size == (17, 9) and JpegImagePlugin.get_sampling(written) == 0, "command line ignored --444")
    check(list(written.quantization[0]) == jpeg.quant_tables(40)[0], "command line ignored -q")
    run = subprocess.run([sys.executable, jpeg.__file__, "t-in.png", "-o", "t-opt.jpg", "-q", "40", "--444", "--optimize"],
                         capture_output=True, text=True)
    check(run.returncode == 0 and "optimized" in run.stdout, f"command line --optimize: {run}")
    if os.path.exists("t-opt.jpg"):
        tuned = open("t-opt.jpg", "rb").read()
        check(len(tuned) < os.path.getsize("t-out.jpg") and theirs_decode(tuned).tobytes() == written.tobytes(),
              "command line ignored --optimize")
    # The summary line must name what was written: Pillow says the file is one grey channel, and progressive.
    run = subprocess.run([sys.executable, jpeg.__file__, "t-in.png", "-o", "t-grey.jpg", "--grey", "--progressive"], capture_output=True, text=True)
    grey = Image.open("t-grey.jpg") if run.returncode == 0 else None
    check(grey is not None and grey.mode == "L" and grey.info.get("progressive"), f"--grey --progressive not read as grey and progressive: {run.stderr}")
    check("greyscale" in run.stdout and "progressive" in run.stdout and "4:2:0" not in run.stdout, f"summary does not describe the file: {run.stdout}")
    run = subprocess.run([sys.executable, jpeg.__file__, "t-in.png"], capture_output=True, text=True)
    check(run.returncode == 0 and os.path.exists("t-in.jpg"), "default output name")
    if os.path.exists("t-in.jpg"):
        check(JpegImagePlugin.get_sampling(theirs_decode(open("t-in.jpg", "rb").read())) == 2, "default is not 4:2:0")
    # Bad flags and missing files say what is wrong in one line, with no traceback.
    for flags, words in [(["t-in.png", "-q", "x"], "whole number"), (["t-in.png", "-q", "0"], "1 to 100"),
                         (["t-in.png", "--refine"], "needs progressive"), (["t-in.png", "--restart", "70000"], "65535"),
                         (["t-none.png"], "No such file"), (["-d", "t-none.jpg"], "No such file")]:
        run = subprocess.run([sys.executable, jpeg.__file__, *flags, "-o", "t-out.jpg"], capture_output=True, text=True)
        check(run.returncode == 1 and words in run.stderr and "Traceback" not in run.stderr, f"command line {flags}: {run.stderr[-200:]}")
    # A bare -o, an output that cannot be written, and -i on a file that is not a JPEG.
    for flags, words in [(["t-in.png", "-o"], "needs a file name"), (["t-in.png", "-o", "t-nodir/x.jpg"], "t-nodir/x.jpg:"),
                         (["-d", "t-out.jpg", "-o", "t-nodir/x.png"], "t-nodir/x.png:"), (["-i", "t-in.png"], "not a JPEG")]:
        run = subprocess.run([sys.executable, jpeg.__file__, *flags], capture_output=True, text=True)
        check(run.returncode == 1 and words in run.stderr and "Traceback" not in run.stderr, f"command line {flags}: {run.stderr[-200:]}")
finally:
    for name in ("t-in.png", "t-out.jpg", "t-in.jpg", "t-opt.jpg", "t-grey.jpg"):
        if os.path.exists(name):
            os.remove(name)
print("the command line writes what it is told to")

# Reading. decode() is tested on files Pillow (libjpeg) wrote, and its pixels are compared with
# Pillow's own decoding of the same file. They differ by a few levels; DOCS.md has why.
def pillow_jpeg(image, **options):
    buf = io.BytesIO()
    image.save(buf, "JPEG", **options)
    return buf.getvalue()


def our_decode(data, where):
    try:
        return jpeg.decode(data)
    except Exception as e:
        check(False, f"{where}: decode raised {e!r}")


readings = []


def against_pillow(data, where, worst=3, floor=None):
    # Per channel, the largest difference from Pillow's decoding, and the PSNR between the two.
    # The floors sit about a decibel under the lowest I measured; upsampling costs the most.
    floor = floor or (51 if "4:2:" in where or "4:4:0" in where else 57)
    got = our_decode(data, where)
    if got is None:
        return
    theirs = theirs_decode(data)
    width, height, rgb = got
    check((width, height) == theirs.size, f"{where}: size {width}x{height}, Pillow {theirs.size}")
    other = theirs.convert("RGB").tobytes()
    if len(rgb) != len(other):
        check(False, f"{where}: {len(rgb)} bytes of pixels, Pillow {len(other)}")
        return
    most = [max(abs(a - b) for a, b in zip(rgb[c::3], other[c::3])) for c in range(3)]
    score = psnr(rgb, other)
    check(max(most) <= worst and score >= floor, f"{where}: off from Pillow by {most}, {score:.2f} dB")
    readings.append((where, most, score))


SAMPLINGS = {0: "4:4:4", 1: "4:2:2", 2: "4:2:0"}
for label, image in IMAGES.items():
    big = image.width * image.height > 10000
    for sub, name in SAMPLINGS.items():
        for quality in ((75,) if big else (10, 50, 90, 100)):
            against_pillow(pillow_jpeg(image, quality=quality, subsampling=sub), f"{label}, q{quality}, {name}")
    grey = image.convert("L")
    # Greyscale has no colour step and no upsampling, so only the IDCTs differ: within 1.
    for quality in ((75,) if big else (10, 90)):
        against_pillow(pillow_jpeg(grey, quality=quality), f"{label}, q{quality}, greyscale", worst=1)
    against_pillow(pillow_jpeg(image, quality=75, optimize=True), f"{label}, q75, 4:2:0, optimize")
# Halved chroma 2 samples wide or less is copied, not blended, as libjpeg does; widths 1 to 6.
# A few dozen pixels make PSNR jumpy, so the 3-level cap does the work here.
for w in range(1, 7):
    for sub in (1, 2):
        tiny = make(w, 5, lambda x, y: ((x * 97 + y * 31) % 256, (x * 53 + y * 89) % 256, (x * 71 + y * 13) % 256))
        against_pillow(pillow_jpeg(tiny, quality=90, subsampling=sub), f"tiny {w}x5, q90, {SAMPLINGS[sub]}", floor=45)
# Pillow's keep_rgb writes R, G and B themselves, marked by an Adobe segment, with no colour step.
for label in ("gradient 33x21", "colour stripes 48x32"):
    against_pillow(pillow_jpeg(IMAGES[label], quality=75, keep_rgb=True), f"{label}, q75, 4:4:4, keep_rgb")
# A flat colour at 4:4:4 is one DC value per block, so only rounding can tell the two apart.
for quality in (50, 90, 100):
    against_pillow(pillow_jpeg(IMAGES["flat colour 40x24"], quality=quality, subsampling=0), f"flat colour, q{quality}, 4:4:4, exact", worst=0)
    against_pillow(pillow_jpeg(make(24, 16, lambda x, y: (90, 90, 90)), quality=quality, subsampling=0), f"flat grey, q{quality}, 4:4:4, exact", worst=0)

# Restart markers: DC prediction starts again at each, and Pillow can put one every few MCUs.
for label in ("gradient 33x21", "colour stripes 48x32", "trace-rays render 640x360"):
    if label not in IMAGES:
        continue
    for sub, options in ((2, dict(restart_marker_blocks=1)), (0, dict(restart_marker_blocks=3)), (1, dict(restart_marker_rows=1))):
        data = pillow_jpeg(IMAGES[label], quality=75, subsampling=sub, **options)
        check(b"\xff\xdd" in data and b"\xff\xd1" in data, f"{label}: Pillow wrote no restart markers for {options}")
        against_pillow(data, f"{label}, q75, {SAMPLINGS[sub]}, {', '.join(f'{k}={v}' for k, v in options.items())}")
# Our own encoder's files as well, though never only them.
for label in ("gradient 33x21", "noise 17x9"):
    image = IMAGES[label]
    for subsample in (True, False):
        against_pillow(jpeg.encode(image.tobytes(), image.width, image.height, 75, subsample), f"{label}, ours, q75, {'4:2:0' if subsample else '4:4:4'}")

print(f"{'decoded against Pillow':64} {'max R, G, B':>12} {'dB':>7}")
for where, most, score in readings:
    if "render" in where or "keep_rgb" in where:
        print(f"{where:64} {str(most):>12} {score:>7.2f}")
for kind in ("4:4:4", "4:2:2", "4:2:0", "greyscale"):
    group = [(m, sc) for w, m, sc in readings if kind in w]
    print(f"{kind}: {len(group)} files, largest difference {max(max(m) for m, _ in group)}, lowest {min(sc for _, sc in group):.2f} dB")
print(f"{len(readings)} files, largest difference {max(max(m) for _, m, _ in readings)}, lowest {min(s for *_, s in readings):.2f} dB")


def refused(data, why, words=""):
    # Broken input must raise ValueError with a reason, never anything else and never decode.
    try:
        jpeg.decode(data)
        check(False, f"{why}: decoded without complaint")
    except ValueError as e:
        check(words.lower() in str(e).lower(), f"{why}: refused, but with {str(e)!r}")
    except Exception as e:
        check(False, f"{why}: raised {e!r} instead of ValueError")


def segments(data):
    # Offsets of the first of each marker up to SOS, so a test can patch one segment.
    pos, found = 2, {}
    while data[pos + 1] != 0xDA:
        found.setdefault(data[pos + 1], pos)
        pos += 2 + int.from_bytes(data[pos + 2:pos + 4], "big")
    found[0xDA] = pos
    return found


# Without the Adobe segment libjpeg goes by the component ids, R, G and B; a JFIF segment means YCbCr.
JFIF = b"\xff\xe0\x00\x10JFIF\x00\x01\x01\x00\x00\x01\x00\x01\x00\x00"
for label in ("gradient 33x21", "colour stripes 48x32"):
    rgb = pillow_jpeg(IMAGES[label], quality=75, keep_rgb=True)
    adobe = segments(rgb)[0xEE]
    bare = rgb[:adobe] + rgb[adobe + 2 + int.from_bytes(rgb[adobe + 2:adobe + 4], "big"):]
    check(0xEE not in segments(bare) and bare[segments(bare)[0xC0] + 10:][:7:3] == b"RGB", f"{label}: not an R, G, B file without Adobe")
    against_pillow(bare, f"{label}, q75, 4:4:4, ids R G B, no Adobe")
    against_pillow(rgb[:2] + JFIF + rgb[2:], f"{label}, q75, 4:4:4, ids R G B, JFIF and Adobe")
    against_pillow(bare[:2] + JFIF + bare[2:], f"{label}, q75, 4:4:4, ids R G B, JFIF")
    check(rgb[adobe + 15] == 0, f"{label}: Pillow's Adobe transform is not 0")
    against_pillow(rgb[:adobe + 15] + b"\x01" + rgb[adobe + 16:], f"{label}, q75, 4:4:4, ids R G B, Adobe says YCbCr")
    ycc = pillow_jpeg(IMAGES[label], quality=75, subsampling=0)
    check(ycc[2:4] == b"\xff\xe0", f"{label}: Pillow's file does not start with JFIF")
    against_pillow(ycc[:2] + ycc[2 + 2 + int.from_bytes(ycc[4:6], "big"):], f"{label}, q75, 4:4:4, no JFIF")

small = pillow_jpeg(IMAGES["noise 17x9"], quality=75)
at = segments(small)
# A lone component is never interleaved, so marking it 2x2 must change nothing; libjpeg agrees.
grey = pillow_jpeg(IMAGES["gradient 33x21"].convert("L"), quality=75)
patched = bytearray(grey)
patched[segments(grey)[0xC0] + 11] = 0x22
against_pillow(bytes(patched), "gradient 33x21, greyscale marked 2x2 sampling", worst=1)
check(our_decode(bytes(patched), "greyscale marked 2x2") == our_decode(grey, "greyscale"), "a lone component's sampling changed the pixels")
sos = at[0xDA]
scan_start = sos + 2 + int.from_bytes(small[sos + 2:sos + 4], "big")
refused(small[:len(small) // 2], "truncated file", "end")
refused(small[2:], "missing SOI", "SOI")
refused(small[:2] + b"\xff\xf7\x00\x02" + small[2:], "unknown marker 0xFFF7", "0xFFF7")
refused(small[:sos] + b"\xff\xc4\x00\x16\x00" + bytes([3] + [0] * 15) + b"\x00\x01\x02" + small[sos:], "DHT with 3 one-bit codes", "more codes")
refused(small[:sos] + b"\xff\xc4\x01\x14\x00" + bytes([0] * 14 + [2, 255]) + bytes(257) + small[sos:], "DHT with 257 codes", "256")
patched = bytearray(small)
patched[sos + 6] = 0x33
refused(bytes(patched), "scan uses Huffman tables 3, never defined", "never defined")
patched = bytearray(small)
patched[at[0xC0] + 12] = 3
refused(bytes(patched), "frame uses quantization table 3, never defined", "never defined")
refused(pillow_jpeg(IMAGES["noise 17x9"], quality=75, streamtype=2), "Pillow's abbreviated file, no tables", "never defined")
# Ones from the first scan byte on: longer than any DC luma code in Annex K, so it matches nothing.
refused(small[:scan_start] + b"\xff\x00" * 4 + small[scan_start + 8:], "a code that matches nothing", "matches nothing")
patched = bytearray(small)
patched[at[0xC0] + 1] = 0xC1
check(our_decode(bytes(patched), "SOF1") == our_decode(small, "SOF0"), "an 8-bit SOF1 file decoded differently from the same file as SOF0")
for marker, words in ((0xCB, "lossless arithmetic"), (0xC3, "lossless"), (0xC2, "progressive")):
    patched = bytearray(small)
    patched[at[0xC0] + 1] = marker
    refused(bytes(patched), f"SOF0 marked 0xFF{marker:02X}", words)
patched = bytearray(small)
patched[at[0xC0] + 4] = 12
refused(bytes(patched), "12-bit precision", "12-bit")
refused(small.replace(b"\xff\xd9", b""), "no EOI", "ends")
restarts = pillow_jpeg(IMAGES["gradient 33x21"], quality=75, restart_marker_blocks=1)
i = restarts.index(b"\xff\xd1")
refused(restarts[:i] + b"\xff\xd2" + restarts[i + 2:], "restart markers out of order", "restart")
# Any marker may have extra 0xFF fill bytes in front (B.1.1.2), a restart marker too.
check(our_decode(restarts.replace(b"\xff\xd1", b"\xff\xff\xff\xd1"), "fill bytes") == our_decode(restarts, "restarts"), "fill bytes before RST1 changed the pixels")
for n in range(len(small)):
    refused(small[:n], f"cut to {n} of {len(small)} bytes")
print(f"every one of the {len(small)} truncations of a {len(small)}-byte file is refused")
# Cut inside the coded data but with EOI put back, so only running out of bits can tell.
for n in range(scan_start, len(small) - 2):
    refused(small[:n] + b"\xff\xd9", f"scan cut to {n - scan_start} bytes, EOI kept", "ends in the middle")


def tiny(dc, ac, scan):
    # An 8x8 greyscale JPEG by hand: every divisor 1, and symbol k's code is k ones then a zero.
    hand = lambda tc, symbols: bytes([tc << 4] + [1] * len(symbols) + [0] * (16 - len(symbols)) + symbols)
    return b"".join([b"\xff\xd8", jpeg.segment(0xFFDB, b"\x00" + b"\x01" * 64),
                     jpeg.segment(0xFFC0, bytes([8, 0, 8, 0, 8, 1, 1, 0x11, 0])),
                     jpeg.segment(0xFFC4, hand(0, dc) + hand(1, ac)),
                     jpeg.segment(0xFFDA, bytes([1, 1, 0x00, 0, 63, 0])), scan, b"\xff\xd9"])


# DC size 3, bits 101 (5), then EOB, padded with ones: 0 101 0 111. DC 5 is 5 / 8 over 128, so 129.
by_hand = tiny([3], [0x00], b"\x57")
check(our_decode(by_hand, "hand-built 8x8") == (8, 8, b"\x81" * 192) and theirs_decode(by_hand).tobytes() == b"\x81" * 64, "hand-built 8x8 is not 129 everywhere")
# A DC difference of size 12 and an AC value of size 11 do not fit 8-bit samples.
refused(tiny([12], [0x00], b"\x40\x03"), "DC difference of size 12", "bigger")
refused(tiny([0], [0x0B, 0x00], b"\x20\x05"), "AC value of size 11", "bigger")
fuzz, decoded = random.Random(11), 0
for n in range(300):
    target = restarts if n % 2 else small
    broken = bytearray(target)
    for _ in range(fuzz.choice((1, 1, 2, 4))):
        broken[fuzz.randrange(2, len(broken))] ^= 1 << fuzz.randrange(8)
    try:
        width, height, rgb = jpeg.decode(bytes(broken))
        check(len(rgb) == 3 * width * height, f"flip {n}: {width}x{height} but {len(rgb)} bytes")
        decoded += 1
    except ValueError:
        pass
    except Exception as e:
        check(False, f"flip {n}: raised {e!r}")
print(f"300 bit-flipped files: {decoded} decoded to something, the rest refused with ValueError")

# The command line: -d reads a JPEG and writes the PNG Pillow then reads back.
open("t-in.jpg", "wb").write(small)
try:
    run = subprocess.run([sys.executable, jpeg.__file__, "-d", "t-in.jpg", "-o", "t-out.png"], capture_output=True, text=True)
    check(run.returncode == 0 and "17x9" in run.stdout, f"command line -d: {run}")
    if os.path.exists("t-out.png"):
        check(Image.open("t-out.png").convert("RGB").tobytes() == jpeg.decode(small)[2], "command line -d wrote other pixels")
    open("t-bad.jpg", "wb").write(small[:100])
    run = subprocess.run([sys.executable, jpeg.__file__, "-d", "t-bad.jpg"], capture_output=True, text=True)
    check(run.returncode != 0 and "end of the file" in run.stderr and "Traceback" not in run.stderr, f"command line -d on a broken file: {run}")
finally:
    for name in ("t-in.jpg", "t-out.png", "t-bad.jpg", "t-bad.png"):
        if os.path.exists(name):
            os.remove(name)
print("the decoder reads what Pillow writes")

# Greyscale: one component, which Pillow must read as an L picture of the right size, about as close
# to the brightness of the original as Pillow's own greyscale file is, and no bigger.
render = Image.open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "trace-rays", "render.png")).convert("RGB")
grey_src = render.convert("L").tobytes()
for opt in (False, True):
    ours = jpeg.encode(render.tobytes(), render.width, render.height, 75, optimize=opt, grey=True)
    back = Image.open(io.BytesIO(ours))
    back.load()
    buf = io.BytesIO()
    render.convert("L").save(buf, "JPEG", quality=75, optimize=opt)
    theirs = Image.open(io.BytesIO(buf.getvalue()))
    check(back.mode == "L" and back.size == render.size, f"grey (optimize {opt}): Pillow read {back.mode} {back.size}")
    close = psnr(back.tobytes(), grey_src) >= psnr(theirs.convert("L").tobytes(), grey_src) - 0.3
    check(close and len(ours) <= len(buf.getvalue()),
          f"grey (optimize {opt}): {len(ours)} bytes at {psnr(back.tobytes(), grey_src):.2f} dB against Pillow's {len(buf.getvalue())}")
print("greyscale files are read by Pillow as one channel, as small as Pillow's own")

# Restart markers change how the bits are framed, never the pixels: Pillow and our decoder must
# read exactly what they read without them, and RST0 to RST7 must come round in order.
image = IMAGES["gradient 33x21"]
for opts in ({}, {"subsample": False}, {"grey": True}, {"optimize": True}):
    plain = jpeg.encode(image.tobytes(), image.width, image.height, **opts)
    for every in (1, 2, 5):
        marked = jpeg.encode(image.tobytes(), image.width, image.height, restart=every, **opts)
        found = [marked[i + 1] - 0xD0 for i in range(len(marked) - 1) if marked[i] == 0xFF and 0xD0 <= marked[i + 1] <= 0xD7]
        side = 16 if opts.get("subsample", True) and not opts.get("grey") else 8
        mcus = -(-image.width // side) * -(-image.height // side)
        check(found == [i % 8 for i in range((mcus - 1) // every)], f"restart {every} {opts}: markers {found}")
        check(Image.open(io.BytesIO(marked)).tobytes() == Image.open(io.BytesIO(plain)).tobytes(), f"restart {every} {opts}: Pillow read other pixels")
        check(our_decode(marked, "restart") == our_decode(plain, "plain"), f"restart {every} {opts}: our decoder read other pixels")
print("restart markers come in order and leave every pixel as it was")

# Progressive and multi-scan files. jpegtran rewrites the scans without touching a coefficient, so
# each file in scans/ must decode to exactly the pixels of the baseline file it was made from.
SCANS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scans")
for name in sorted(os.listdir(SCANS)):
    if name.endswith(".jpg") and "_" in name:
        source = name.split("_")[0] + ".jpg"
        ours = our_decode(open(os.path.join(SCANS, name), "rb").read(), name)
        check(ours is not None and ours == our_decode(open(os.path.join(SCANS, source), "rb").read(), source),
              f"{name} decoded to other pixels than {source}")
# Pillow's progressive files are separate encodes, so they are held to libjpeg's reading instead.
for label in ("gradient 33x21", "noise 17x9", "flat colour 40x24"):
    for sub, kind in ((0, "4:4:4"), (1, "4:2:2"), (2, "4:2:0")):
        against_pillow(pillow_jpeg(IMAGES[label], quality=75, subsampling=sub, progressive=True), f"{label}, q75, {kind}, progressive")
    against_pillow(pillow_jpeg(IMAGES[label].convert("L"), quality=75, progressive=True), f"{label}, q75, greyscale, progressive", worst=1)
# 4:4:0 (luma 1x2): Pillow cannot write it, so this is a 4:2:2 file turned with jpegtran -transpose.
against_pillow(open(os.path.join(SCANS, "440.jpg"), "rb").read(), "jpegtran's 29x37, 4:4:0")
against_pillow(pillow_jpeg(IMAGES["gradient 33x21"], quality=90, progressive=True, optimize=True, restart_marker_blocks=2),
               "gradient 33x21, q90, 4:2:0, progressive, optimized, restarts")
print("progressive and per-component files decode exactly as their baseline sources, and as libjpeg reads Pillow's")


def scans_in(data):
    # (start of each SOS segment, start of the marker after its coded data).
    found, pos = [], 2
    while data[pos + 1] != 0xD9:
        n = int.from_bytes(data[pos + 2:pos + 4], "big")
        if data[pos + 1] != 0xDA:
            pos += 2 + n
            continue
        end = pos + 2 + n
        while not (data[end] == 0xFF and data[end + 1] not in (0, *range(0xD0, 0xD8))):
            end += 1
        found.append((pos, end))
        pos = end
    return found


prog = open(os.path.join(SCANS, "420_successive.jpg"), "rb").read()
sos = scans_in(prog)[0][0]
header_end = sos + 2 + int.from_bytes(prog[sos + 2:sos + 4], "big")
patched = bytearray(prog)
patched[header_end - 2] = 5  # the DC scan's Se: a band from 0 to 5 mixes DC and AC
refused(bytes(patched), "a progressive scan from 0 to 5", "not valid")
patched[header_end - 2], patched[header_end - 1] = 0, 0x0E
refused(bytes(patched), "a progressive scan with Al = 14", "not valid")
split = open(os.path.join(SCANS, "420_per_component.jpg"), "rb").read()
spans = scans_in(split)
refused(split[:spans[-1][0]] + b"\xff\xd9", "a per-component file missing its last scan", "in no scan")
refused(split[:spans[0][1]] + split[spans[0][0]:], "a baseline component scanned twice", "two baseline scans")
# One end-of-band symbol can stand for 32,767 blocks, so blocks are only made when a scan reaches
# them. A header grown to 60000x60000 runs out of bits in the DC scan instead of asking for memory.
plain = open(os.path.join(SCANS, "420_progressive.jpg"), "rb").read()
sof = plain.index(b"\xff\xc2")
refused(plain[:sof + 5] + b"\xea\x60\xea\x60" + plain[sof + 9:], "a progressive header claiming 60000x60000")
# A flat picture's AC scans are all end-of-band runs, so without its DC scans (Ss = 0, the byte
# three from the end of the SOS header) no scan reaches any block.
flat = pillow_jpeg(IMAGES["flat colour 40x24"], quality=75, progressive=True)
spans = scans_in(flat)
ss_of = lambda a: flat[a + 2 + int.from_bytes(flat[a + 2:a + 4], "big") - 3]
ac_only = flat
for a, b in reversed(spans):
    if not ss_of(a):
        ac_only = ac_only[:a] + ac_only[b:]
refused(ac_only, "a progressive file without its DC scans", "never reach")
for n in range(0, len(prog), 7):
    refused(prog[:n], f"progressive file cut to {n} of {len(prog)} bytes")
fuzz, decoded = random.Random(12), 0
for n in range(200):
    broken = bytearray(prog)
    for _ in range(fuzz.choice((1, 2, 4))):
        broken[fuzz.randrange(2, len(broken))] ^= 1 << fuzz.randrange(8)
    try:
        width, height, rgb = jpeg.decode(bytes(broken))
        check(len(rgb) == 3 * width * height, f"progressive flip {n}: {width}x{height} but {len(rgb)} bytes")
        decoded += 1
    except ValueError:
        pass
    except Exception as e:
        check(False, f"progressive flip {n}: raised {e!r}")
print(f"broken progressive scans refused; 200 bit-flipped files: {decoded} decoded, the rest refused with ValueError")

# Arithmetic coding: the *_arith* files in scans/ are jpegtran -arithmetic of their sources, checked above
# with the rest. Here, DAC entries out of range are refused, and damaged arithmetic data never crashes.
ari = open(os.path.join(SCANS, "420_arith_successive.jpg"), "rb").read()
dac = ari.index(b"\xff\xcc")
check(ari[dac + 1] == 0xCC and int.from_bytes(ari[dac + 2:dac + 4], "big") > 2, "the arithmetic file has no DAC segment to patch")
for entry, why in ((b"\x10\x00", "AC K of 0"), (b"\x10\x40", "AC K of 64"), (b"\x00\x12", "DC L above U"), (b"\x20\x05", "table class 2"),
                   (b"\x04\x10", "table 4")):
    refused(ari[:dac + 4] + entry + ari[dac + 6:], f"DAC with {why}", "DAC")
refused(ari[:dac + 2] + b"\x00\x05\x10" + ari[dac + 5:], "a DAC of odd length", "DAC")
# jpegtran writes DAC even with the values a reader defaults to, so without any DAC each file reads the same.
for name in sorted(os.listdir(SCANS)):
    if "_arith" in name:
        data = open(os.path.join(SCANS, name), "rb").read()
        bare = data
        while b"\xff\xcc" in bare:
            at = bare.index(b"\xff\xcc")
            bare = bare[:at] + bare[at + 2 + int.from_bytes(bare[at + 2:at + 4], "big"):]
        check(bare != data and our_decode(bare, name + " without DAC") == our_decode(data, name), f"{name} without DAC read differently")
# DAC set to what it already defaults to changes nothing; set to other values it changes how the data reads.
ac_entry = ari.index(b"\x10\x05", dac)
same = jpeg.decode(ari)
check(jpeg.decode(ari[:ac_entry] + b"\x10\x05" + ari[ac_entry + 2:]) == same, "rewriting DAC's defaults changed the pixels")
try:
    check(jpeg.decode(ari[:ac_entry] + b"\x10\x01" + ari[ac_entry + 2:]) != same, "DAC's K was ignored")
except ValueError:
    pass
fuzz, decoded = random.Random(13), 0
for n in range(200):
    broken = bytearray(ari)
    for _ in range(fuzz.choice((1, 2, 4))):
        broken[fuzz.randrange(2, len(broken))] ^= 1 << fuzz.randrange(8)
    try:
        width, height, rgb = jpeg.decode(bytes(broken))
        check(len(rgb) == 3 * width * height, f"arithmetic flip {n}: {width}x{height} but {len(rgb)} bytes")
        decoded += 1
    except ValueError:
        pass
    except Exception as e:
        check(False, f"arithmetic flip {n}: raised {e!r}")
print(f"arithmetic files: bad DAC entries refused; 200 bit-flipped files: {decoded} decoded, the rest refused with ValueError")

def scan_headers(data):
    # Each SOS segment's components, then Ss, Se and Ah << 4 | Al; table numbers are the encoder's own choice.
    # 0xFF 0xDA cannot occur inside scan data, where every 0xFF is followed by 0x00 or a restart.
    out, at = [], data.find(b"\xff\xda")
    while at != -1:
        length = int.from_bytes(data[at + 2:at + 4], "big")
        body = data[at + 4:at + 2 + length]
        out.append(tuple(body[1:1 + 2 * body[0]:2]) + tuple(body[-3:]))
        at = data.find(b"\xff\xda", at + 2 + length)
    return out


# The progressive encoder sends the very same coefficients in several scans, so Pillow (libjpeg)
# and our decoder must both read it as exactly the pixels of the baseline file, at every layout.
sizes = []
for label, image in IMAGES.items():
    for opts in ({}, {"subsample": False}, {"grey": True}):
        args = (image.tobytes(), image.width, image.height, 75)
        base, prog = jpeg.encode(*args, optimize=True, **opts), jpeg.encode(*args, progressive=True, **opts)
        check(b"\xff\xc2" in prog, f"{label} {opts}: no SOF2 marker in the progressive file")
        check(theirs_decode(prog).tobytes() == theirs_decode(base).tobytes(), f"{label} {opts}: Pillow read our progressive file differently")
        check(our_decode(prog, label) == our_decode(base, label), f"{label} {opts}: our decoder read our progressive file differently")
        sizes.append((label, opts, len(base), len(prog)))
        refined = jpeg.encode(*args, progressive=True, refine=True, **opts)
        check(theirs_decode(refined).tobytes() == theirs_decode(base).tobytes(), f"{label} {opts}: Pillow read our refined file differently")
        check(our_decode(refined, label) == our_decode(base, label), f"{label} {opts}: our decoder read our refined file differently")
        # The same scans as libjpeg's default script, which Pillow's progressive files use.
        theirs = pillow_jpeg(image.convert("L") if opts.get("grey") else image, quality=75, progressive=True,
                             **({} if opts.get("grey") else {"subsampling": 0 if "subsample" in opts else 2}))
        check(scan_headers(refined) == scan_headers(theirs), f"{label} {opts}: scans {scan_headers(refined)} are not libjpeg's")
        check(any(h[-1] >> 4 for h in scan_headers(refined)), f"{label} {opts}: no refinement scan")
try:
    jpeg.encode(b"\x00" * 3, 1, 1, progressive=True, restart=1)
    check(False, "progressive with restart markers was accepted")
except ValueError:
    pass
# A refinement band whose only nonzero coefficient, at 20, was nonzero already: its bit waits for the end
# of band, and the 19 zeros before it need no ZRL, since no newly nonzero coefficient follows them.
symbols = []
recorder = type("Recorder", (dict,), {"__missing__": lambda self, sym: symbols.append(sym) or (0, 1)})()
quiet = type("Quiet", (), {"write": lambda self, value, n: None})()
jpeg.refine_band(quiet, recorder, [[0] * 20 + [3] + [0] * 43], 1, 63, 0)
check(symbols == [0x00], f"refining an old coefficient after 19 zeros wrote symbols {symbols}, not one end of band")
try:
    jpeg.encode(b"\x00" * 3, 1, 1, refine=True)
    check(False, "refine without progressive was accepted")
except ValueError:
    pass
render = [(b, p) for label, opts, b, p in sizes if "render" in label and not opts]
print("progressive files read by Pillow and by us as exactly the baseline pixels;",
      f"the render: {render[0][0]} bytes optimized baseline, {render[0][1]} progressive" if render else "")

# EXIF orientation: upright=True must turn the pixels exactly as Pillow's exif_transpose does.
def exif(order, entries, gap=0):
    # A TIFF header, gap spare bytes, then one IFD of (tag, type, value) entries, in either byte order.
    num = lambda v, n: v.to_bytes(n, "little" if order == b"II" else "big")
    ifd = num(len(entries), 2) + b"".join(num(t, 2) + num(k, 2) + num(1, 4) + num(v, 2) + b"\0\0" for t, k, v in entries)
    return b"Exif\0\0" + order + num(42, 2) + num(8 + gap, 4) + bytes(gap) + ifd + num(0, 4)


def with_app1(data, body):
    return data[:2] + b"\xff\xe1" + (len(body) + 2).to_bytes(2, "big") + body + data[2:]


def turned_like_pillow(data, where):
    from PIL import ImageOps
    got = our_decode(data, where)
    try:
        width, height, rgb = jpeg.decode(data, upright=True)
    except Exception as e:
        return check(False, f"{where}: upright decode raised {e!r}")
    theirs = ImageOps.exif_transpose(theirs_decode(data)).convert("RGB")
    check((width, height) == theirs.size, f"{where}: upright size {width}x{height}, Pillow {theirs.size}")
    other = theirs.tobytes()
    worst = max(abs(a - b) for a, b in zip(rgb, other)) if len(rgb) == len(other) else None
    check(worst is not None and worst <= 3, f"{where}: upright pixels off from Pillow's by {worst}")
    check(got is not None and got[:2] == theirs_decode(data).size, f"{where}: decode() without upright turned the picture")


base = IMAGES["gradient 33x21"]
for o in range(1, 9):
    e = Image.Exif()
    e[0x0112] = o
    turned_like_pillow(pillow_jpeg(base, quality=90, subsampling=0, exif=e.tobytes()), f"Pillow's EXIF, orientation {o}")
plain = pillow_jpeg(base, quality=90, subsampling=0)
for order in (b"II", b"MM"):
    for o in (3, 6, 8):
        # The orientation second in its IFD, after an ImageWidth entry, as cameras often write it.
        turned_like_pillow(with_app1(plain, exif(order, [(0x0100, 3, 33), (0x0112, 3, o)])), f"{order.decode()} EXIF, orientation {o}")
    # An IFD that does not start straight after the header, so its offset has to be followed.
    turned_like_pillow(with_app1(plain, exif(order, [(0x0112, 3, 6)], gap=10)), f"{order.decode()} EXIF, IFD at byte 18")
for body, why in ((exif(b"MM", [(0x0112, 3, 9)]), "orientation 9"), (exif(b"II", [(0x0112, 4, 6)]), "orientation stored as a LONG"),
                  (exif(b"II", [(0x0112, 3, 6)])[:20], "IFD cut short"), (b"Exif\0\0XX" + bytes(20), "no byte order")):
    got = our_decode(with_app1(plain, body), why)
    try:
        check(jpeg.decode(with_app1(plain, body), upright=True) == got, f"broken EXIF ({why}) turned the picture")
    except Exception as e:
        check(False, f"broken EXIF ({why}) raised {e!r}")
check(jpeg.decode(with_app1(with_app1(plain, exif(b"II", [(0x0112, 3, 1)])), exif(b"II", [(0x0112, 3, 6)])), upright=True)[:2] == (21, 33),
      "a second Exif segment was not ignored")
# -d writes a PNG, which has no orientation tag, so it writes the picture upright.
open("t-turned.jpg", "wb").write(with_app1(plain, exif(b"II", [(0x0112, 3, 6)])))
try:
    run = subprocess.run([sys.executable, jpeg.__file__, "-d", "t-turned.jpg", "-o", "t-turned.png"], capture_output=True, text=True)
    check(run.returncode == 0 and "21x33" in run.stdout, f"command line -d on orientation 6: {run}")
finally:
    for name in ("t-turned.jpg", "t-turned.png"):
        if os.path.exists(name):
            os.remove(name)
print("EXIF orientation 1 to 8, both byte orders, turned as Pillow's exif_transpose turns them; broken EXIF ignored")

# Quality read back: libjpeg, through Pillow, saves at every quality 1 to 100, and the answer must be
# that quality, or one whose tables libjpeg writes identically. Pillow's own reader gives the tables.
def saved(q, image, **more):
    out = io.BytesIO()
    # With a quality, Pillow scales custom tables too; q=None writes them as given.
    image.save(out, "JPEG", **({"quality": q} if q else {}), **more)
    return out.getvalue()


colour, grey = Image.new("RGB", (16, 16), (200, 30, 40)), Image.new("L", (16, 16), 90)
tables = lambda data: Image.open(io.BytesIO(data)).quantization
for image in (colour, grey):
    for q in range(1, 101):
        got, exact = jpeg.quality(saved(q, image))
        check(exact and (got == q or tables(saved(got, image)) == tables(saved(q, image))), f"{image.mode} quality {q} read as {got}, {exact}")
# Exact from both tables in colour: a chroma table from another quality is not a match.
mixed = saved(None, colour, qtables=[tables(saved(80, colour))[0], tables(saved(30, colour))[1]])
check(jpeg.quality(mixed)[1] is False, "luma from 80 and chroma from 30 called an IJG quality")
check(jpeg.quality(saved(None, colour, qtables=[[3] * 64, [5] * 64]))[1] is False, "flat tables called an IJG quality")
check(jpeg.quality(jpeg.encode(colour.tobytes(), 16, 16, 37)) == (37, True), "our own quality 37 not read back")
try:
    jpeg.quality(b"\xff\xd8\xff\xd9")
    check(False, "a JPEG with no tables gave a quality")
except ValueError:
    pass
open("t-q.jpg", "wb").write(saved(85, colour))
open("t-flat.jpg", "wb").write(saved(None, colour, qtables=[[3] * 64, [5] * 64]))
try:
    run = subprocess.run([sys.executable, jpeg.__file__, "-i", "t-q.jpg", "t-flat.jpg"], capture_output=True, text=True)
    check(run.returncode == 0 and "t-q.jpg: quality 85" in run.stdout and "t-flat.jpg: nearest IJG quality" in run.stdout, f"-i: {run}")
finally:
    for name in ("t-q.jpg", "t-flat.jpg"):
        os.remove(name)
print("quality read back from the tables at all 100 libjpeg settings, colour and grey; other tables flagged")

# CMYK, as print work and stock photos come: Pillow writes it inverted with an Adobe marker, and reads
# it back inverted even without one. Ours must match its RGB within 1, the IDCTs' own difference.
rendered = Image.open(RENDER).resize((161, 97))
# Pillow's own RGB to CMYK sets K to 0 everywhere, so K here is the picture's lightness, flipped left to right.
cmyk = Image.merge("CMYK", rendered.split()[:3] + (rendered.convert("L").transpose(Image.Transpose.FLIP_LEFT_RIGHT),))
for opts in (dict(subsampling=0), dict(subsampling=2), dict(progressive=True)):
    data = saved(90, cmyk, **opts)
    at = data.find(b"\xff\xee")
    bare = data[:at] + data[at + 2 + int.from_bytes(data[at + 2:at + 4], "big"):]
    for name, packed in (("with", data), ("without", bare)):
        ours, theirs = jpeg.decode(packed)[2], Image.open(io.BytesIO(packed)).convert("RGB").tobytes()
        check(max(abs(a - b) for a, b in zip(ours, theirs)) <= 1, f"CMYK {opts} {name} the Adobe marker: off from Pillow")
    # YCCK, Adobe transform 2, as Photoshop writes CMYK: the same bytes read with the first three as YCbCr.
    ycck = data[:at + 15] + b"\x02" + data[at + 16:]
    ours, theirs = jpeg.decode(ycck)[2], Image.open(io.BytesIO(ycck)).convert("RGB").tobytes()
    check(max(abs(a - b) for a, b in zip(ours, theirs)) <= 2, f"YCCK {opts}: off from Pillow by {max(abs(a - b) for a, b in zip(ours, theirs))}")
    check(ours != jpeg.decode(data)[2], f"YCCK {opts}: read as plain CMYK")
print("CMYK and YCCK read as Pillow reads them, 4:4:4, 4:2:0 and progressive, with and without the Adobe marker")

def four_one_one(image, quality, sampling=0x41):
    # Pillow reads 4:1:1 but cannot write it, so this lays one out from jpeg.py's encoder parts:
    # each MCU is four luma blocks in a row, then one Cb and one Cr, each the mean of four samples.
    hy, vy = sampling >> 4, sampling & 15
    y_plane, cb, cr = jpeg.planes(image.tobytes(), image.width, image.height, 8 * max(hy, vy))
    shrink = lambda p: [[sum(p[r * vy + j][c * hy + i] for j in range(vy) for i in range(hy)) / (hy * vy)
                         for c in range(len(p[0]) // hy)] for r in range(len(p) // vy)]
    cb, cr = shrink(cb), shrink(cr)
    lq, cq = jpeg.quant_tables(quality)
    codes = [jpeg.huffman_codes(t) for t in (jpeg.DC_LUMA, jpeg.AC_LUMA, jpeg.DC_CHROMA, jpeg.AC_CHROMA)]
    block = lambda p, x, y: [p[y + j][x + i] for j in range(8) for i in range(8)]
    w, prev = jpeg.BitWriter(), [0, 0, 0]
    for my in range(-(-image.height // (8 * vy))):
        for mx in range(-(-image.width // (8 * hy))):
            for j in range(vy):
                for i in range(hy):
                    zz = jpeg.coefficients(block(y_plane, (mx * hy + i) * 8, (my * vy + j) * 8), lq)
                    prev[0] = jpeg.encode_block(w, zz, prev[0], *codes[:2])
            for c, p in ((1, cb), (2, cr)):
                prev[c] = jpeg.encode_block(w, jpeg.coefficients(block(p, mx * 8, my * 8), cq), prev[c], *codes[2:])
    w.flush()
    dqt = b"\x00" + bytes(lq[z] for z in jpeg.ZIGZAG) + b"\x01" + bytes(cq[z] for z in jpeg.ZIGZAG)
    sof = struct.pack(">BHHB", 8, image.height, image.width, 3) + bytes([1, sampling, 0, 2, 0x11, 1, 3, 0x11, 1])
    dht = b"".join(bytes([k]) + bytes(t[0]) + t[1] for k, t in zip((0x00, 0x10, 0x01, 0x11), (jpeg.DC_LUMA, jpeg.AC_LUMA, jpeg.DC_CHROMA, jpeg.AC_CHROMA)))
    return b"".join([b"\xff\xd8", jpeg.segment(0xFFDB, dqt), jpeg.segment(0xFFC0, sof), jpeg.segment(0xFFC4, dht),
                     jpeg.segment(0xFFDA, bytes([3, 1, 0x00, 2, 0x11, 3, 0x11, 0, 63, 0])), bytes(w.out), b"\xff\xd9"])


# 4:1:1 (DV and some older cameras) was refused. Past 2x, libjpeg repeats each chroma sample.
for label in ("gradient 33x21", "colour stripes 48x32", "noise 17x9"):
    for sampling, name in ((0x41, "4:1:1"), (0x14, "1x4"), (0x42, "4x2")):
        against_pillow(four_one_one(IMAGES[label], 90, sampling), f"{label}, q90, {name}", floor=45)
print("4:1:1 and other chroma ratios past 2x read as Pillow reads them")

# --size: the highest quality that fits, checked against every quality rather than the search's own steps.
image = IMAGES["gradient 64x48"]
sizes = {q: len(jpeg.encode(image.tobytes(), 64, 48, q)) for q in range(1, 101)}
for budget in (sizes[1], sizes[37] + 5, sizes[80], sizes[100], sizes[100] + 1000):
    q, packed = jpeg.fit(image.tobytes(), 64, 48, budget)
    check(len(packed) <= budget and packed == jpeg.encode(image.tobytes(), 64, 48, q), f"fit({budget}) gave q{q}")
    check(all(sizes[k] > budget for k in range(q + 1, 101)), f"fit({budget}) stopped at q{q}, but a higher one fits")
try:
    jpeg.fit(image.tobytes(), 64, 48, sizes[1] - 1)
    check(False, "fit took a budget below quality 1")
except ValueError as e:
    check("quality 1" in str(e), f"fit refused with {e}")
image.save("t-fit.png")
try:
    run = subprocess.run([sys.executable, jpeg.__file__, "t-fit.png", "--size", str(sizes[50]), "-o", "t-fit.jpg"], capture_output=True, text=True)
    check(run.returncode == 0 and os.path.getsize("t-fit.jpg") <= sizes[50] and "quality " in run.stdout, f"--size: {run}")
    for flags, words in [(["--size", "x"], "whole number"), (["--size", "10"], "quality 1"), (["--size", "900", "-q", "50"], "not both")]:
        run = subprocess.run([sys.executable, jpeg.__file__, "t-fit.png", *flags, "-o", "t-fit.jpg"], capture_output=True, text=True)
        check(run.returncode == 1 and words in run.stderr and "Traceback" not in run.stderr, f"command line {flags}: {run.stderr[-200:]}")
finally:
    for name in ("t-fit.png", "t-fit.jpg"):
        if os.path.exists(name):
            os.remove(name)
print("--size picks the highest quality that fits the budget")

# 16-bit quantization tables (Pq=1): Pillow writes them when a divisor passes 255, and both decoders must agree.
buf = io.BytesIO()
IMAGES["gradient 64x48"].save(buf, "JPEG", qtables=[list(range(300, 364)), list(range(100, 164))])
check(b"\xff\xdb\x00\x83\x10" in buf.getvalue(), "Pillow did not write a 16-bit DQT")
against_pillow(buf.getvalue(), "16-bit DQT", floor=51)
print("16-bit quantization tables read as Pillow reads them")


# A 16-bit grey PNG, written by hand, not by Pillow: its samples must scale to 8 bits, not clip to white above 255.
def png16(path, width, height, samples):
    def chunk(kind, body):
        return struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body))
    rows = b"".join(b"\0" + b"".join(struct.pack(">H", v) for v in samples[y * width:(y + 1) * width]) for y in range(height))
    open(path, "wb").write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 16, 0, 0, 0, 0))
                           + chunk(b"IDAT", zlib.compress(rows)) + chunk(b"IEND", b""))
ramp = [round(i * 65535 / 255) for i in range(256)]
png16("t-16.png", 16, 16, ramp)
try:
    got = jpeg.open_rgb(Image.open("t-16.png")).tobytes()
    check(all(got[3 * i] == i and got[3 * i] == got[3 * i + 1] == got[3 * i + 2] for i in range(256)), "a 16-bit grey PNG did not scale to 8 bits")
    run = subprocess.run([sys.executable, jpeg.__file__, "t-16.png", "-o", "t-16.jpg", "-q", "100", "--444"], capture_output=True, text=True)
    back = Image.open("t-16.jpg").convert("L").tobytes()
    check(run.returncode == 0 and max(abs(back[i] - i) for i in range(256)) <= 4, f"16-bit grey PNG from the command line: {run.stderr[-200:]}")
finally:
    for name in ("t-16.png", "t-16.jpg"):
        if os.path.exists(name):
            os.remove(name)
print("16-bit grey PNGs are scaled to 8 bits, not turned white")

# Transparency: a fully transparent pixel must come out white, not the black that sits under it, and half alpha black must be mid grey.
try:
    rgba = Image.new("RGBA", (16, 16), (0, 0, 0, 0))
    rgba.paste((0, 0, 0, 255), (0, 0, 8, 16))
    rgba.paste((0, 0, 0, 128), (8, 0, 16, 8))
    flat = jpeg.open_rgb(rgba)
    check(flat.getpixel((4, 4)) == (0, 0, 0) and flat.getpixel((12, 12)) == (255, 255, 255), "opaque black or transparent black flattened wrongly")
    check(flat.getpixel((12, 4)) == (127, 127, 127), f"half transparent black over white should be 127, got {flat.getpixel((12, 4))}")
    la = Image.new("LA", (4, 4), (0, 0))
    pal = Image.new("P", (4, 4), 0)
    pal.info["transparency"] = 0
    check(jpeg.open_rgb(la).getpixel((1, 1)) == (255, 255, 255), "transparent grey with alpha came out dark")
    check(jpeg.open_rgb(pal).getpixel((1, 1)) == (255, 255, 255), "a palette PNG with a transparent index came out dark")
    rgba.save("t-alpha.png")
    run = subprocess.run([sys.executable, jpeg.__file__, "t-alpha.png", "-o", "t-alpha.jpg", "-q", "100", "--444"], capture_output=True, text=True)
    back = Image.open("t-alpha.jpg").convert("RGB")
    check(run.returncode == 0 and min(back.getpixel((12, 12))) >= 251 and max(back.getpixel((4, 4))) <= 4, f"transparent PNG from the command line: {run.stderr[-200:]}")
finally:
    for name in ("t-alpha.png", "t-alpha.jpg"):
        if os.path.exists(name):
            os.remove(name)
print("transparent pixels are flattened onto white, not left black")

print("FAILURES" if failures else "ok")
sys.exit(1 if failures else 0)
