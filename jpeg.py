# Writes and reads baseline JPEGs: YCbCr, 8x8 DCT, quantization, zigzag, then Huffman coding.
# Run: python jpeg.py IN.png [-o OUT.jpg] [-q 75] [--444] [--grey] [--optimize], or -d IN.jpg [-o OUT.png], or -i FILE.jpg ...
import math
import struct
import sys
import types

# Annex K.1, in natural (row by row) order. Quality scales them; see quant_tables.
LUMA_Q = [16, 11, 10, 16, 24, 40, 51, 61,
          12, 12, 14, 19, 26, 58, 60, 55,
          14, 13, 16, 24, 40, 57, 69, 56,
          14, 17, 22, 29, 51, 87, 80, 62,
          18, 22, 37, 56, 68, 109, 103, 77,
          24, 35, 55, 64, 81, 104, 113, 92,
          49, 64, 78, 87, 103, 121, 120, 101,
          72, 92, 95, 98, 112, 100, 103, 99]
CHROMA_Q = [17, 18, 24, 47, 99, 99, 99, 99,
            18, 21, 26, 66, 99, 99, 99, 99,
            24, 26, 56, 99, 99, 99, 99, 99,
            47, 66, 99, 99, 99, 99, 99, 99] + [99] * 32

# ZIGZAG[k] is the natural-order index of the k-th coefficient sent.
ZIGZAG = [0, 1, 8, 16, 9, 2, 3, 10, 17, 24, 32, 25, 18, 11, 4, 5,
          12, 19, 26, 33, 40, 48, 41, 34, 27, 20, 13, 6, 7, 14, 21, 28,
          35, 42, 49, 56, 57, 50, 43, 36, 29, 22, 15, 23, 30, 37, 44, 51,
          58, 59, 52, 45, 38, 31, 39, 46, 53, 60, 61, 54, 47, 55, 62, 63]

# Annex K.3 to K.6: how many codes of each length 1..16, then the symbols in code order.
DC_LUMA = ([0, 1, 5, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0], bytes(range(12)))
DC_CHROMA = ([0, 3, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0], bytes(range(12)))
AC_LUMA = ([0, 2, 1, 3, 3, 2, 4, 3, 5, 5, 4, 4, 0, 0, 1, 0x7D], bytes.fromhex(
    "01020300041105122131410613516107227114328191a1082342b1c11552d1f0"
    "2433627282090a161718191a25262728292a3435363738393a434445464748494a"
    "535455565758595a636465666768696a737475767778797a838485868788898a"
    "92939495969798999aa2a3a4a5a6a7a8a9aab2b3b4b5b6b7b8b9bac2c3c4c5c6c7c8c9ca"
    "d2d3d4d5d6d7d8d9dae1e2e3e4e5e6e7e8e9eaf1f2f3f4f5f6f7f8f9fa"))
AC_CHROMA = ([0, 2, 1, 2, 4, 4, 3, 4, 7, 5, 4, 4, 0, 1, 2, 0x77], bytes.fromhex(
    "000102031104052131061241510761711322328108144291a1b1c109233352f0"
    "156272d10a162434e125f11718191a262728292a35363738393a434445464748494a"
    "535455565758595a636465666768696a737475767778797a82838485868788898a"
    "92939495969798999aa2a3a4a5a6a7a8a9aab2b3b4b5b6b7b8b9bac2c3c4c5c6c7c8c9ca"
    "d2d3d4d5d6d7d8d9dae2e3e4e5e6e7e8e9eaf2f3f4f5f6f7f8f9fa"))

# The DCT as a matrix: row u holds C(u)/2 * cos((2x+1)u pi/16), so a block's DCT is M f M^T.
DCT = [[(math.sqrt(0.125) if u == 0 else 0.5) * math.cos((2 * x + 1) * u * math.pi / 16) for x in range(8)]
       for u in range(8)]


def quant_tables(quality):
    # The IJG formula: 50 is the table as printed, lower scales it up, higher down to all ones at 100.
    if not 1 <= quality <= 100:
        raise ValueError("quality must be 1 to 100")
    scale = 5000 // quality if quality < 50 else 200 - 2 * quality
    return [[min(max((q * scale + 50) // 100, 1), 255) for q in table] for table in (LUMA_Q, CHROMA_Q)]


def huffman_codes(table):
    # Canonical codes (Annex C): count up within a length, then shift left for the next length.
    bits, values = table
    codes, code, k = {}, 0, 0
    for length in range(1, 17):
        for _ in range(bits[length - 1]):
            codes[values[k]] = (code, length)
            code += 1
            k += 1
        code <<= 1
    return codes


def build_table(counts):
    # Annex K.2 (figures K.1 to K.4), as libjpeg does it. counts holds 256 symbol counts.
    # A dummy symbol 256 with count 1 takes the all-ones code, then is dropped; see DOCS.md.
    freq = list(counts) + [1]
    size, others = [0] * 257, [-1] * 257
    while True:
        # The two least frequent; ties go to the higher symbol, so the dummy ends up deepest.
        c1 = max((i for i in range(257) if freq[i]), key=lambda i: (-freq[i], i))
        rest = [i for i in range(257) if freq[i] and i != c1]
        if not rest:
            break
        c2 = max(rest, key=lambda i: (-freq[i], i))
        freq[c1] += freq[c2]
        freq[c2] = 0
        for c in (c1, c2):
            size[c] += 1
            while others[c] >= 0:
                c = others[c]
                size[c] += 1
        c = c1
        while others[c] >= 0:
            c = others[c]
        others[c] = c2
    bits = [0] * (max(size) + 1)
    for i in range(257):
        if size[i]:
            bits[size[i]] += 1
    # K.3: while a code is longer than 16, move two leaves up and split a shorter leaf to make room.
    for i in range(len(bits) - 1, 16, -1):
        while bits[i]:
            j = i - 2
            while not bits[j]:
                j -= 1
            bits[i] -= 2
            bits[i - 1] += 1
            bits[j + 1] += 2
            bits[j] -= 1
    bits = (bits + [0] * 17)[:17]
    # Drop the dummy: it is last in code order, so it takes one code from the longest length.
    longest = max(i for i in range(17) if bits[i])
    bits[longest] -= 1
    values = bytes(i for length in range(1, max(size) + 1) for i in range(256) if size[i] == length)
    return bits[1:], values


class Tally:
    # Stands in for a code table on the first pass: counts each symbol asked for, codes nothing.
    def __init__(self):
        self.counts = [0] * 256

    def __getitem__(self, symbol):
        self.counts[symbol] += 1
        return 0, 0


def ycbcr(r, g, b):
    # JFIF's conversion, full range 0..255 for all three.
    return (0.299 * r + 0.587 * g + 0.114 * b,
            -0.168736 * r - 0.331264 * g + 0.5 * b + 128,
            0.5 * r - 0.418688 * g - 0.081312 * b + 128)


def planes(rgb, width, height, mcu):
    # Three level-shifted planes, padded to whole MCUs by repeating the last row and column.
    pw, ph = -(-width // mcu) * mcu, -(-height // mcu) * mcu
    out = ([], [], [])
    for y in range(ph):
        row = min(y, height - 1) * width
        rows = ([], [], [])
        for x in range(pw):
            i = 3 * (row + min(x, width - 1))
            for plane, v in zip(rows, ycbcr(rgb[i], rgb[i + 1], rgb[i + 2])):
                plane.append(v - 128)
        for plane, r in zip(out, rows):
            plane.append(r)
    return out


def halve(plane):
    # 4:2:0: each chroma sample is the mean of a 2x2 square, centred between the four pixels.
    return [[(a[2 * x] + a[2 * x + 1] + b[2 * x] + b[2 * x + 1]) / 4 for x in range(len(a) // 2)]
            for a, b in zip(plane[0::2], plane[1::2])]


def fdct(block):
    # Separable: rows first, then columns. block and result are 64 values in natural order.
    rows = [[sum(block[8 * y + x] * DCT[u][x] for x in range(8)) for u in range(8)] for y in range(8)]
    return [sum(DCT[v][y] * rows[y][u] for y in range(8)) for v in range(8) for u in range(8)]


def coefficients(block, q):
    # DCT, divide by the table, round, then read out in zigzag order. Float noise is snapped off
    # first so an exact half (1020 / 136) rounds away from zero, as libjpeg does; see DOCS.md.
    f = fdct(block)
    out = []
    for z in ZIGZAG:
        v = round(f[z], 6) / q[z]
        out.append(int(v + 0.5) if v >= 0 else -int(0.5 - v))
    return out


def category(v):
    # The size class of v, and its bits: v itself if positive, else v - 1 in that many bits.
    s = abs(v).bit_length()
    return s, (v if v >= 0 else v + (1 << s) - 1)


class BitWriter:
    # JPEG packs bits high end first, and a 0x00 follows every 0xFF so it cannot read as a marker.
    def __init__(self):
        self.out = bytearray()
        self.acc = 0
        self.count = 0

    def write(self, value, n):
        self.acc = (self.acc << n) | (value & ((1 << n) - 1))
        self.count += n
        while self.count >= 8:
            self.count -= 8
            byte = (self.acc >> self.count) & 0xFF
            self.out.append(byte)
            if byte == 0xFF:
                self.out.append(0)
        self.acc &= (1 << self.count) - 1

    def flush(self):
        # The last byte is filled with ones.
        if self.count:
            self.write((1 << (8 - self.count)) - 1, 8 - self.count)


def encode_block(w, zz, prev_dc, dc, ac):
    # DC is sent as the change from the last block of this component; AC as (zeros before, size).
    s, bits = category(zz[0] - prev_dc)
    w.write(*dc[s])
    w.write(bits, s)
    run = 0
    for v in zz[1:]:
        if v == 0:
            run += 1
            continue
        while run > 15:
            w.write(*ac[0xF0])
            run -= 16
        s, bits = category(v)
        w.write(*ac[(run << 4) | s])
        w.write(bits, s)
        run = 0
    if run:
        w.write(*ac[0x00])
    return zz[0]


def ac_band(w, ac, zzs, ss, se, al=0):
    # One component's coefficients ss to se in every block, less their al low bits. Blocks with nothing
    # left in the band are sent as one end-of-band run (G.1.2.2): symbol r << 4, then r more bits of the count.
    eobrun = 0

    def end_run():
        nonlocal eobrun
        if eobrun:
            r = eobrun.bit_length() - 1
            w.write(*ac[r << 4])
            w.write(eobrun - (1 << r), r)
            eobrun = 0
    for zz in zzs:
        band = [v >> al if v >= 0 else -(-v >> al) for v in zz[ss:se + 1]]
        if any(band):
            end_run()
            run = 0
            for v in band:
                if v == 0:
                    run += 1
                    continue
                while run > 15:
                    w.write(*ac[0xF0])
                    run -= 16
                s, bits = category(v)
                w.write(*ac[(run << 4) | s])
                w.write(bits, s)
                run = 0
            if not run:
                continue
        eobrun += 1  # this block's band ends here, so it joins the run
        if eobrun == 0x7FFF:
            end_run()
    end_run()


def refine_band(w, ac, zzs, ss, se, al):
    # Bit al of coefficients ss to se, as libjpeg's encode_mcu_AC_refine: a coefficient that becomes
    # nonzero is a (zeros before, 1) symbol and its sign; one already nonzero sends its bit raw. DOCS.md.
    eobrun, pending = 0, []  # pending: the raw bits of the blocks in the end-of-band run

    def end_run():
        nonlocal eobrun, pending
        if eobrun:
            r = eobrun.bit_length() - 1
            w.write(*ac[r << 4])
            w.write(eobrun - (1 << r), r)
            for bit in pending:
                w.write(bit, 1)
            eobrun, pending = 0, []
    for zz in zzs:
        mags = [abs(v) >> al for v in zz[ss:se + 1]]
        last_new = max((k for k, m in enumerate(mags) if m == 1), default=-1)
        run, bits = 0, []
        for k, m in enumerate(mags):
            if m == 0:
                run += 1
                continue
            while run > 15 and k <= last_new:
                end_run()
                w.write(*ac[0xF0])
                run -= 16
                for bit in bits:
                    w.write(bit, 1)
                bits = []
            if m > 1:
                bits.append(m & 1)
                continue
            end_run()
            w.write(*ac[(run << 4) | 1])
            w.write(1 if zz[ss + k] > 0 else 0, 1)
            for bit in bits:
                w.write(bit, 1)
            run, bits = 0, []
        if run or bits:
            eobrun += 1
            pending += bits
            # libjpeg caps the buffered bits at 1000 less a block's worth, so a decoder's buffer stays small.
            if eobrun == 0x7FFF or len(pending) > 937:
                end_run()
    end_run()


def coded(scan, n):
    # A scan written twice: once to count its symbols, then with n Huffman tables built from them.
    tallies = [Tally() for _ in range(n)]
    scan(types.SimpleNamespace(write=lambda value, bits: None), *tallies)
    tables = [build_table(t.counts) for t in tallies]
    w = BitWriter()
    scan(w, *(huffman_codes(t) for t in tables))
    w.flush()
    return tables, bytes(w.out)


# Scans as components, first and last coefficient, then Ah and Al: the bits already sent and those
# still held back. SPECTRAL sends every bit at once; REFINE is libjpeg's jpeg_simple_progression.
SPECTRAL = [((0, 1, 2), 0, 0, 0, 0), ((0,), 1, 5, 0, 0), ((0,), 6, 63, 0, 0), ((1,), 1, 63, 0, 0), ((2,), 1, 63, 0, 0)]
REFINE = [((0, 1, 2), 0, 0, 0, 1), ((0,), 1, 5, 0, 2), ((2,), 1, 63, 0, 1), ((1,), 1, 63, 0, 1), ((0,), 6, 63, 0, 2),
          ((0,), 1, 63, 2, 1), ((0, 1, 2), 0, 0, 1, 0), ((2,), 1, 63, 1, 0), ((1,), 1, 63, 1, 0), ((0,), 1, 63, 1, 0)]


def progressive_scans(units, grids, script):
    # Each scan in the script, with Huffman tables built for it; greyscale keeps the scans of component 0.
    out = []
    for comps, ss, se, ah, al in script:
        comps = [c for c in comps if c < len(grids)]
        if not comps:
            continue
        if ss == 0 and ah:
            # A DC refinement is one raw bit a block, with no Huffman table.
            w = BitWriter()
            for c, zz in units:
                w.write(zz[0] >> al & 1, 1)
            w.flush()
            tables, data = [], bytes(w.out)
        elif ss == 0:
            def dc_scan(w, *dc):
                prev = [0, 0, 0]
                for c, zz in units:
                    v = zz[0] >> al
                    s, bits = category(v - prev[c])
                    w.write(*dc[min(c, 1)][s])
                    w.write(bits, s)
                    prev[c] = v
            tables, data = coded(dc_scan, min(len(grids), 2))
        else:
            band = refine_band if ah else ac_band
            tables, data = coded(lambda w, ac: band(w, ac, grids[comps[0]], ss, se, al), 1)
        if tables:
            cls = 0x10 if ss else 0x00
            out.append(segment(0xFFC4, b"".join(bytes([cls | slot]) + bytes(t[0]) + t[1] for slot, t in enumerate(tables))))
        selectors = b"".join(bytes([c + 1, 0 if ss else min(c, 1) << 4]) for c in comps)
        out += [segment(0xFFDA, bytes([len(comps)]) + selectors + bytes([ss, se, ah << 4 | al])), data]
    return b"".join(out)


def segment(marker, body):
    return struct.pack(">HH", marker, len(body) + 2) + body


def encode(rgb, width, height, quality=75, subsample=True, optimize=False, grey=False, restart=0, progressive=False,
           refine=False):
    # rgb is width * height * 3 bytes, row by row. Returns the bytes of a JFIF file.
    # optimize counts this picture's symbols first and builds its own Huffman tables from them.
    if not 0 <= restart < 65536:
        raise ValueError("restart is 0 to 65535 MCUs")
    if progressive and restart:
        raise ValueError("restart markers are not written in progressive files")
    if refine and not progressive:
        raise ValueError("refine is a progressive script, so it needs progressive")
    if not (0 < width < 65536 and 0 < height < 65536) or len(rgb) != width * height * 3:
        raise ValueError("rgb must be width * height * 3 bytes, each side 1 to 65535")
    luma_q, chroma_q = quant_tables(quality)
    # grey keeps only the brightness channel: one block per MCU, one component in the file.
    mcu = 16 if subsample and not grey else 8
    y_plane, cb, cr = planes(rgb, width, height, mcu)
    if subsample:
        cb, cr = halve(cb), halve(cr)

    def block(plane, x0, y0):
        return [plane[y0 + j][x0 + i] for j in range(8) for i in range(8)]

    # Interleaved: each MCU holds its luma blocks left to right, top to bottom, then one Cb and one Cr.
    blocks, at = [], ({}, {}, {})  # at: each component's blocks by (row, column), for progressive scans
    for my in range(0, len(y_plane), mcu):
        for mx in range(0, len(y_plane[0]), mcu):
            for dy in range(0, mcu, 8):
                for dx in range(0, mcu, 8):
                    blocks.append((0, coefficients(block(y_plane, mx + dx, my + dy), luma_q)))
                    at[0][(my + dy) // 8, (mx + dx) // 8] = blocks[-1][1]
            if not grey:
                cx, cy = (mx // 2, my // 2) if subsample else (mx, my)
                blocks.append((1, coefficients(block(cb, cx, cy), chroma_q)))
                blocks.append((2, coefficients(block(cr, cx, cy), chroma_q)))
                at[1][cy // 8, cx // 8], at[2][cy // 8, cx // 8] = blocks[-2][1], blocks[-1][1]

    # restart: every that many MCUs, end the byte, write RST0 to RST7 in turn and start DC from zero,
    # so a damaged byte spoils only up to the next marker.
    per_mcu = (mcu // 8) ** 2 + (0 if grey else 2)

    def code(w, dc_l, ac_l, dc_c=None, ac_c=None):
        prev = [0, 0, 0]
        for i, (c, zz) in enumerate(blocks):
            if restart and i and i % (per_mcu * restart) == 0:
                w.flush()
                w.out += bytes([0xFF, 0xD0 + (i // (per_mcu * restart) - 1) % 8])
                prev = [0, 0, 0]
            prev[c] = encode_block(w, zz, prev[c], *((dc_l, ac_l) if c == 0 else (dc_c, ac_c)))

    tables = (DC_LUMA, AC_LUMA) if grey else (DC_LUMA, AC_LUMA, DC_CHROMA, AC_CHROMA)
    if optimize:
        tallies = [Tally() for _ in tables]
        code(types.SimpleNamespace(write=lambda value, n: None, flush=lambda: None, out=bytearray()), *tallies)
        tables = [build_table(t.counts) for t in tallies]
    w = BitWriter()
    code(w, *(huffman_codes(t) for t in tables))
    w.flush()

    if progressive:
        # A scan of one component covers only that component's own blocks, not the MCU padding.
        own = lambda w, h: [(r, c) for r in range(-(-h // 8)) for c in range(-(-w // 8))]
        cw, ch = (-(-width // 2), -(-height // 2)) if subsample else (width, height)
        grids = [[at[0][k] for k in own(width, height)]] + ([] if grey else [[at[c][k] for k in own(cw, ch)] for c in (1, 2)])
        # A lone component's DC scan is not interleaved either, so it too goes block by block.
        units = [(0, zz) for zz in grids[0]] if grey else blocks
    luma_sampling = 0x22 if subsample else 0x11
    dqt = b"\x00" + bytes(luma_q[z] for z in ZIGZAG)
    if grey:
        sof = struct.pack(">BHHB", 8, height, width, 1) + bytes([1, 0x11, 0])
        sos = bytes([1, 1, 0x00, 0, 63, 0])
    else:
        dqt += b"\x01" + bytes(chroma_q[z] for z in ZIGZAG)
        sof = struct.pack(">BHHB", 8, height, width, 3) + bytes([1, luma_sampling, 0, 2, 0x11, 1, 3, 0x11, 1])
        sos = bytes([3, 1, 0x00, 2, 0x11, 3, 0x11, 0, 63, 0])
    head = [b"\xff\xd8", segment(0xFFE0, b"JFIF\0\x01\x01\x00" + struct.pack(">HHBB", 1, 1, 0, 0)), segment(0xFFDB, dqt)]
    if progressive:
        return b"".join(head + [segment(0xFFC2, sof), progressive_scans(units, grids, REFINE if refine else SPECTRAL), b"\xff\xd9"])
    return b"".join(head + [
        segment(0xFFC0, sof),
        segment(0xFFC4, b"".join(bytes([tc_th]) + bytes(t[0]) + t[1] for tc_th, t in
                                 zip((0x00, 0x10, 0x01, 0x11), tables))),
        segment(0xFFDD, struct.pack(">H", restart)) if restart else b"",
        segment(0xFFDA, sos),
        bytes(w.out),
        b"\xff\xd9",
    ])


# Reading. Everything from here on trusts nothing in the file; see DOCS.md.
REFUSED = {0xC3: "lossless (SOF3)", 0xCB: "lossless arithmetic coded (SOF11)", 0xDC: "DNL marker"}
REFUSED.update({m: f"hierarchical (marker 0xFF{m:02X})" for m in (0xC5, 0xC6, 0xC7, 0xCD, 0xCE, 0xCF, 0xDE, 0xDF)})
BYTE_BITS = [format(i, "08b") for i in range(256)]


def lookup_table(counts, symbols):
    # A list indexed by the next 16 bits; every entry that starts with a code's bits holds (symbol, length).
    table, code, k = [None] * 65536, 0, 0
    for length in range(1, 17):
        for _ in range(counts[length - 1]):
            if code >= 1 << length:
                raise ValueError("a Huffman table has more codes than its lengths leave room for")
            shift = 16 - length
            table[code << shift:(code + 1) << shift] = [(symbols[k], length)] * (1 << shift)
            code += 1
            k += 1
        code <<= 1
    return table


def read_tables(marker, body, qt, huff):
    # DQT and DHT may each hold several tables back to back.
    while body:
        kind, slot = body[0] >> 4, body[0] & 15
        if marker == 0xDB:
            if kind > 1:
                raise ValueError("a DQT segment has a bad precision")
            size = 64 * (kind + 1)
            if slot > 3 or len(body) < 1 + size:
                raise ValueError("a DQT segment is cut short or has a table id above 3")
            vals = struct.unpack(">64H", body[1:1 + size]) if kind else body[1:65]
            if not all(vals):
                raise ValueError("a quantization table has a zero divisor")
            qt[slot], body = list(vals), body[1 + size:]
            continue
        if kind > 1 or slot > 3 or len(body) < 17:
            raise ValueError("a DHT segment is cut short or has a bad table class or id")
        counts = body[1:17]
        total = sum(counts)
        if total > 256 or len(body) < 17 + total:
            raise ValueError("a DHT segment lists more than 256 codes or is cut short")
        huff[kind, slot] = lookup_table(counts, body[17:17 + total])
        body = body[17 + total:]


def read_frame(body):
    # SOF0 or SOF2: precision, height, width, then (id, sampling, table) per component.
    if len(body) < 6:
        raise ValueError("the frame header (SOF) is cut short")
    precision, height, width, n = struct.unpack(">BHHB", body[:6])
    if precision != 8:
        raise ValueError(f"{precision}-bit samples are not supported, only 8-bit")
    if not (width and height):
        raise ValueError("a width or height of 0 (height set later by DNL) is not supported")
    if n not in (1, 3, 4) or len(body) != 6 + 3 * n:
        raise ValueError(f"{n} components are not supported, only 1 (greyscale), 3 (YCbCr or RGB) or 4 (CMYK)")
    comps = [dict(id=body[i], h=body[i + 1] >> 4, v=body[i + 1] & 15, tq=body[i + 2]) for i in range(6, 6 + 3 * n, 3)]
    if n == 1:
        comps[0].update(h=1, v=1)  # a lone component is never interleaved, so its factors mean nothing
    hmax, vmax = max(c["h"] for c in comps), max(c["v"] for c in comps)
    for c in comps:
        if not (0 < c["h"] <= 4 and 0 < c["v"] <= 4) or hmax % c["h"] or vmax % c["v"]:
            raise ValueError(f"sampling factors {[(c['h'], c['v']) for c in comps]} are not supported")
    if len({c["id"] for c in comps}) != n:
        raise ValueError("two components share an id")
    return width, height, comps


def entropy_data(data, pos):
    # The coded bytes up to the next marker, 0xFF 0x00 turned back into 0xFF, split at each RSTn.
    pieces, rsts, piece = [], [], bytearray()
    while True:
        i = data.find(b"\xff", pos)
        if i < 0 or i + 1 >= len(data):
            raise ValueError("the file ends inside the scan data")
        piece += data[pos:i]
        after = data[i + 1]
        if after == 0:
            piece.append(0xFF)
            pos = i + 2
        elif after == 0xFF:
            pos = i + 1
        elif 0xD0 <= after <= 0xD7:
            pieces.append(piece)
            rsts.append(after - 0xD0)
            piece, pos = bytearray(), i + 2
        else:
            pieces.append(piece)
            return pieces, rsts, i


def idct(coef):
    # The inverse of fdct, M^T F M: down each column that holds anything, then along the rows.
    g = [([sum(DCT[v][y] * col[v] for v in range(8) if col[v]) for y in range(8)], DCT[u])
         for u in range(8) for col in (coef[u::8],) if any(col)]
    return [min(max(int(sum(c[y] * m[x] for c, m in g) + 128.5), 0), 255) for y in range(8) for x in range(8)]


def symbol_at(bits, pos, table):
    entry = table[int(bits[pos:pos + 16], 2)]
    if entry is None:
        raise ValueError("a Huffman code in the scan data matches nothing in its table")
    return entry[0], pos + entry[1]


def received(bits, pos, size, most):
    # The next size bits as a signed value (EXTEND in F.2.2.1); most is what 8-bit samples allow.
    if size > most:
        raise ValueError("a coefficient is bigger than 8-bit baseline allows")
    value = int(bits[pos:pos + size], 2) if size else 0
    if size and value < 1 << (size - 1):
        value -= (1 << size) - 1
    return value, pos + size


def read_block(bits, pos, dc, ac):
    # One baseline block: the DC difference, then (zeros, size) pairs to EOB, in zigzag order.
    coef = [0] * 64
    k = 0
    while k < 64:
        entry = (ac if k else dc)[int(bits[pos:pos + 16], 2)]
        if entry is None:
            raise ValueError("a Huffman code in the scan data matches nothing in its table")
        symbol, n = entry
        pos += n
        run, size = (0, symbol) if k == 0 else (symbol >> 4, symbol & 15)
        if size > (11 if k == 0 else 10):
            raise ValueError("a coefficient is bigger than 8-bit baseline allows")
        if k and not size:
            if run != 15:
                break
            k += 16
            continue
        k += run
        if k > 63:
            raise ValueError("a block has more than 64 coefficients")
        value = int(bits[pos:pos + size], 2) if size else 0
        pos += size
        if size and value < 1 << (size - 1):
            value -= (1 << size) - 1
        coef[k] = value
        k += 1
    return pos, coef


def ac_first(bits, pos, ac, blk, ss, se, al, eobrun):
    # The first pass over a band: like a baseline block's AC part, scaled up by Al, except that an
    # end-of-band can stand for a whole run of blocks with nothing in this band (G.1.2.2).
    if eobrun:
        return pos, eobrun - 1
    k = ss
    while k <= se:
        symbol, pos = symbol_at(bits, pos, ac)
        run, size = symbol >> 4, symbol & 15
        if not size:
            if run == 15:
                k += 16
                continue
            # 2^run blocks end here, this one included, plus run more bits of count.
            eobrun = (1 << run) - 1 + (int(bits[pos:pos + run], 2) if run else 0)
            return pos + run, eobrun
        k += run
        if k > se:
            raise ValueError("a block has more coefficients than its scan's band holds")
        blk[k], pos = received(bits, pos, size, 10)
        blk[k] <<= al
        k += 1
    return pos, 0


def ac_refine(bits, pos, ac, blk, ss, se, al, eobrun):
    # A later pass sends one more bit of each coefficient already known, and places coefficients
    # that only now become 1 or -1 at this precision, counting runs in zeros alone (G.1.2.3).
    p1, m1 = 1 << al, -1 << al
    k = ss
    if not eobrun:
        while k <= se:
            symbol, pos = symbol_at(bits, pos, ac)
            run, size, value = symbol >> 4, symbol & 15, 0
            if size:
                if size != 1:
                    raise ValueError("a refinement scan sent a new coefficient of more than one bit")
                value = p1 if bits[pos] == "1" else m1
                pos += 1
            elif run != 15:
                eobrun = (1 << run) + (int(bits[pos:pos + run], 2) if run else 0)
                pos += run
                break
            while k <= se:
                if blk[k]:
                    if bits[pos] == "1" and not blk[k] & p1:
                        blk[k] += p1 if blk[k] >= 0 else m1
                    pos += 1
                elif run:
                    run -= 1
                else:
                    break
                k += 1
            if value:
                if k > se:
                    raise ValueError("a block has more coefficients than its scan's band holds")
                blk[k] = value
            k += 1
    if eobrun:
        # Inside an end-of-band run only the known coefficients get their bit.
        for k in range(k, se + 1):
            if blk[k]:
                if bits[pos] == "1" and not blk[k] & p1:
                    blk[k] += p1 if blk[k] >= 0 else m1
                pos += 1
        eobrun -= 1
    return pos, eobrun


def own_blocks(c, width, height, hmax, vmax):
    # How many blocks across and down a component's own samples cover, before MCU padding.
    return -(-(-(-width * c["h"] // hmax)) // 8), -(-(-(-height * c["v"] // vmax)) // 8)


ZEROS = (0,) * 64

# T.81 Table D.2, one entry per probability state: (Qe, next state after an LPS, next after an MPS,
# whether an LPS swaps which symbol is more probable). 113 is libjpeg's fixed one-half, for signs.
QE = [(0x5A1D, 1, 1, 1), (0x2586, 14, 2, 0), (0x1114, 16, 3, 0), (0x080B, 18, 4, 0), (0x03D8, 20, 5, 0),
      (0x01DA, 23, 6, 0), (0x00E5, 25, 7, 0), (0x006F, 28, 8, 0), (0x0036, 30, 9, 0), (0x001A, 33, 10, 0),
      (0x000D, 35, 11, 0), (0x0006, 9, 12, 0), (0x0003, 10, 13, 0), (0x0001, 12, 13, 0), (0x5A7F, 15, 15, 1),
      (0x3F25, 36, 16, 0), (0x2CF2, 38, 17, 0), (0x207C, 39, 18, 0), (0x17B9, 40, 19, 0), (0x1182, 42, 20, 0),
      (0x0CEF, 43, 21, 0), (0x09A1, 45, 22, 0), (0x072F, 46, 23, 0), (0x055C, 48, 24, 0), (0x0406, 49, 25, 0),
      (0x0303, 51, 26, 0), (0x0240, 52, 27, 0), (0x01B1, 54, 28, 0), (0x0144, 56, 29, 0), (0x00F5, 57, 30, 0),
      (0x00B7, 59, 31, 0), (0x008A, 60, 32, 0), (0x0068, 62, 33, 0), (0x004E, 63, 34, 0), (0x003B, 32, 35, 0),
      (0x002C, 33, 9, 0), (0x5AE1, 37, 37, 1), (0x484C, 64, 38, 0), (0x3A0D, 65, 39, 0), (0x2EF1, 67, 40, 0),
      (0x261F, 68, 41, 0), (0x1F33, 69, 42, 0), (0x19A8, 70, 43, 0), (0x1518, 72, 44, 0), (0x1177, 73, 45, 0),
      (0x0E74, 74, 46, 0), (0x0BFB, 75, 47, 0), (0x09F8, 77, 48, 0), (0x0861, 78, 49, 0), (0x0706, 79, 50, 0),
      (0x05CD, 48, 51, 0), (0x04DE, 50, 52, 0), (0x040F, 50, 53, 0), (0x0363, 51, 54, 0), (0x02D4, 52, 55, 0),
      (0x025C, 53, 56, 0), (0x01F8, 54, 57, 0), (0x01A4, 55, 58, 0), (0x0160, 56, 59, 0), (0x0125, 57, 60, 0),
      (0x00F6, 58, 61, 0), (0x00CB, 59, 62, 0), (0x00AB, 61, 63, 0), (0x008F, 61, 32, 0), (0x5B12, 65, 65, 1),
      (0x4D04, 80, 66, 0), (0x412C, 81, 67, 0), (0x37D8, 82, 68, 0), (0x2FE8, 83, 69, 0), (0x293C, 84, 70, 0),
      (0x2379, 86, 71, 0), (0x1EDF, 87, 72, 0), (0x1AA9, 87, 73, 0), (0x174E, 72, 74, 0), (0x1424, 72, 75, 0),
      (0x119C, 74, 76, 0), (0x0F6B, 74, 77, 0), (0x0D51, 75, 78, 0), (0x0BB6, 77, 79, 0), (0x0A40, 77, 48, 0),
      (0x5832, 80, 81, 1), (0x4D1C, 88, 82, 0), (0x438E, 89, 83, 0), (0x3BDD, 90, 84, 0), (0x34EE, 91, 85, 0),
      (0x2EAE, 92, 86, 0), (0x299A, 93, 87, 0), (0x2516, 86, 71, 0), (0x5570, 88, 89, 1), (0x4CA9, 95, 90, 0),
      (0x44D9, 96, 91, 0), (0x3E22, 97, 92, 0), (0x3824, 99, 93, 0), (0x32B4, 99, 94, 0), (0x2E17, 93, 86, 0),
      (0x56A8, 95, 96, 1), (0x4F46, 101, 97, 0), (0x47E5, 102, 98, 0), (0x41CF, 103, 99, 0), (0x3C3D, 104, 100, 0),
      (0x375E, 99, 93, 0), (0x5231, 105, 102, 0), (0x4C0F, 106, 103, 0), (0x4639, 107, 104, 0), (0x415E, 103, 99, 0),
      (0x5627, 105, 106, 1), (0x50E7, 108, 107, 0), (0x4B85, 109, 103, 0), (0x5597, 110, 109, 0), (0x504F, 111, 107, 0),
      (0x5A10, 110, 111, 1), (0x5522, 112, 109, 0), (0x59EB, 112, 111, 1), (0x5A1D, 113, 113, 0)]


class Arith:
    # The decoder of T.81 Annex D as libjpeg runs it. A bin is a state number, plus 128 when the
    # more probable symbol is 1. Past the end of the data it reads zeros, as the standard says.
    def __init__(self, data):
        self.data, self.pos, self.c, self.a, self.ct = data, 0, 0, 0, -16

    def bit(self, bins, i):
        while self.a < 0x8000:
            self.ct -= 1
            if self.ct < 0:
                self.c = self.c << 8 | (self.data[self.pos] if self.pos < len(self.data) else 0)
                self.pos += 1
                self.ct += 8
                if self.ct < 0:
                    self.ct += 1
                    if self.ct == 0:
                        self.a = 0x8000  # the first two bytes are in; doubled to 0x10000 below
            self.a <<= 1
        sv = bins[i]
        qe, lps, mps, switch = QE[sv & 127]
        self.a -= qe
        top = self.a << self.ct
        if self.c >= top:
            # The interval chosen is the one of size qe: the LPS, unless the MPS's part had shrunk below it.
            self.c -= top
            swap = self.a >= qe
            self.a = qe
        elif self.a < 0x8000:
            swap = self.a < qe
        else:
            return sv >> 7
        if swap:
            bins[i] = (sv & 128 ^ switch << 7) | lps
            return sv >> 7 ^ 1
        bins[i] = sv & 128 | mps
        return sv >> 7


def arith_dc(dec, bins, ctx, s, lower, upper):
    # A DC difference (F.2.4.1): zero or not, sign, magnitude category, then its bits. Which bins
    # are used depends on the difference before (ctx[s]), sorted by DAC's limits L and U.
    st = ctx[s]
    if not dec.bit(bins, st):
        ctx[s] = 0
        return 0
    sign = dec.bit(bins, st + 1)
    st += 2 + sign
    m = dec.bit(bins, st)
    if m:
        st = 20
        while dec.bit(bins, st):
            m <<= 1
            if m == 0x8000:
                raise ValueError("an arithmetic coded DC difference is too large")
            st += 1
    if m < (1 << lower) >> 1:
        ctx[s] = 0
    elif m > (1 << upper) >> 1:
        ctx[s] = 12 + 4 * sign
    else:
        ctx[s] = 4 + 4 * sign
    return -arith_bits(dec, bins, st + 14, m) if sign else arith_bits(dec, bins, st + 14, m)


def arith_bits(dec, bins, st, m):
    # The bits below the top one of a magnitude, each in the same bin, then one added (F.2.4.3).
    v = m
    while m := m >> 1:
        if dec.bit(bins, st):
            v |= m
    return v + 1


def arith_ac(dec, bins, fixed, blk, ss, se, al, kx):
    # AC coefficients ss..se (F.2.4.2): before each, an end-of-block decision, then a zero-or-not one per
    # coefficient until one is not; kx is DAC's K, where the magnitude bins change.
    k = ss
    while k <= se:
        st = 3 * (k - 1)
        if dec.bit(bins, st):
            return
        while not dec.bit(bins, st + 1):
            st += 3
            k += 1
            if k > se:
                raise ValueError("an arithmetic coded block has more coefficients than its band holds")
        sign = dec.bit(fixed, 0)
        st += 2
        m = dec.bit(bins, st)
        if m and dec.bit(bins, st):
            m <<= 1
            st = 189 if k <= kx else 217
            while dec.bit(bins, st):
                m <<= 1
                if m == 0x8000:
                    raise ValueError("an arithmetic coded coefficient is too large")
                st += 1
        v = arith_bits(dec, bins, st + 14, m)
        blk[k] = (-v if sign else v) << al
        k += 1


def arith_refine(dec, bins, fixed, blk, ss, se, al):
    # A refinement pass (G.1.3.3): known coefficients get one more bit, and new ones of size one
    # arrive, with an end-of-block decision only past the last coefficient known before.
    p1, m1 = 1 << al, -1 << al
    last = next((k for k in range(se, 0, -1) if blk[k]), 0)
    k = ss
    while k <= se:
        st = 3 * (k - 1)
        if k > last and dec.bit(bins, st):
            return
        while True:
            if blk[k]:
                if dec.bit(bins, st + 2):
                    blk[k] += m1 if blk[k] < 0 else p1
                break
            if dec.bit(bins, st + 1):
                blk[k] = m1 if dec.bit(fixed, 0) else p1
                break
            st += 3
            k += 1
            if k > se:
                raise ValueError("an arithmetic coded block has more coefficients than its band holds")
        k += 1


def read_scan(data, pos, body, frame, qt, huff, interval, coefs, progressive, arith=None):
    # Decodes one scan into coefs (per component: its quantization table and blocks, zigzag order)
    # and returns where the next marker starts. DOCS.md, "Progressive files", has the four kinds.
    # arith holds DAC's conditioning for an arithmetic coded file, and is None for a Huffman one.
    width, height, comps = frame
    ns = body[0] if body else 0
    if not ns or len(body) != 4 + 2 * ns:
        raise ValueError("the SOS segment has the wrong length")
    ss, se, ah, al = body[-3], body[-2], body[-1] >> 4, body[-1] & 15
    if not progressive and (ss, se, ah, al) != (0, 63, 0, 0):
        raise ValueError("a baseline scan must hold all 64 coefficients at full precision")
    if progressive and (se > 63 or ss > se or (ss == 0) != (se == 0) or (ss and ns != 1) or ah > 13 or al > 13):
        raise ValueError(f"a progressive scan with Ss={ss} Se={se} Ah={ah} Al={al} is not valid")
    hmax, vmax = max(c["h"] for c in comps), max(c["v"] for c in comps)
    mcux, mcuy = -(-width // (8 * hmax)), -(-height // (8 * vmax))
    by_id = {c["id"]: c for c in comps}
    scan = []
    for i in range(1, 1 + 2 * ns, 2):
        c = by_id.pop(body[i], None)
        if c is None:
            raise ValueError(f"the scan names component {body[i]}, which is not in the frame or is named twice")
        td, ta = body[i + 1] >> 4, body[i + 1] & 15
        needed = [("quantization", qt, c["tq"], c["tq"])]
        if ss == 0 and not ah and arith is None:
            needed.append(("DC Huffman", huff, (0, td), td))
        if se and arith is None:
            needed.append(("AC Huffman", huff, (1, ta), ta))
        for kind, table, key, slot in needed:
            if key not in table:
                raise ValueError(f"component {c['id']} uses {kind} table {slot}, which was never defined")
        if c["id"] in coefs and not progressive:
            raise ValueError(f"component {c['id']} is in two baseline scans")
        # The quantization table is taken when a component is first seen, as libjpeg does.
        # Blocks are made only when the data reaches them, so a header cannot ask for memory alone.
        q, blocks = coefs.setdefault(c["id"], (qt[c["tq"]], {}))
        scan.append((c, *((td, ta) if arith is not None else (huff.get((0, td)), huff.get((1, ta)))), blocks, mcux * c["h"]))
    if ns > 1:
        # Interleaved: an MCU holds each component's h by v blocks in turn.
        total = mcux * mcuy
        units = lambda u: [(s, (u // mcux * c["v"] + j) * bw + u % mcux * c["h"] + i)
                           for s, (c, _, _, _, bw) in enumerate(scan) for j in range(c["v"]) for i in range(c["h"])]
    else:
        # A lone component is read block by block, over its own size rather than whole MCUs.
        c, _, _, _, bw = scan[0]
        cbw, cbh = own_blocks(c, width, height, hmax, vmax)
        total = cbw * cbh
        units = lambda u: [(0, u // cbw * bw + u % cbw)]
    interval = interval or total
    pieces, rsts, end_pos = entropy_data(data, pos)
    if len(rsts) != -(-total // interval) - 1 or rsts != [i % 8 for i in range(len(rsts))]:
        raise ValueError(f"expected {-(-total // interval) - 1} restart markers in order, found {len(rsts)} numbered {rsts[:8]}")
    unit = 0
    for piece in pieces:
        if arith is not None:
            # Every restart starts the coder and its statistics again, as the DC predictions are.
            dec, ctx, pred, fixed = Arith(piece), [0] * ns, [0] * ns, [113]
            dc_bins = {sc[1]: [0] * 64 for sc in scan}
            ac_bins = {sc[2]: [0] * 256 for sc in scan}
            for _ in range(min(interval, total - unit)):
                for s, b in units(unit):
                    _, td, ta, blocks, _ = scan[s]
                    blk = blocks.setdefault(b, [0] * 64)
                    if ss == 0 and not ah:
                        pred[s] += arith_dc(dec, dc_bins[td], ctx, s, *arith.get((0, td), (0, 1)))
                        blk[0] = pred[s] << al
                        if se:
                            arith_ac(dec, ac_bins[ta], fixed, blk, 1, se, 0, arith.get((1, ta), 5))
                    elif ss == 0:
                        if dec.bit(fixed, 0):
                            blk[0] |= 1 << al
                    elif not ah:
                        arith_ac(dec, ac_bins[ta], fixed, blk, ss, se, al, arith.get((1, ta), 5))
                    else:
                        arith_refine(dec, ac_bins[ta], fixed, blk, ss, se, al)
                unit += 1
            continue
        bits = "".join(map(BYTE_BITS.__getitem__, piece))
        end = len(bits)
        # Zeros past the end (as libjpeg does) always read as some code, so running out is caught
        # by the check after each block, not mistaken for a bad code. One block reads < 2048 bits.
        bits += "0" * 2048
        pos, pred, eobrun = 0, [0] * ns, 0
        for _ in range(min(interval, total - unit)):
            for s, b in units(unit):
                _, dc, ac, blocks, _ = scan[s]
                blk = blocks.get(b)
                if blk is None:
                    # Inside an end-of-band run an unseen block stays all zeros and is not written.
                    blk = ZEROS if progressive and eobrun else blocks.setdefault(b, [0] * 64)
                if not progressive:
                    pos, zz = read_block(bits, pos, dc, ac)
                    pred[s] += zz[0]
                    zz[0] = pred[s]
                    blk[:] = zz
                elif ss == 0 and not ah:
                    size, pos = symbol_at(bits, pos, dc)
                    diff, pos = received(bits, pos, size, 11)
                    pred[s] += diff
                    blk[0] = pred[s] << al
                elif ss == 0:
                    if bits[pos] == "1":
                        blk[0] |= 1 << al
                    pos += 1
                elif not ah:
                    pos, eobrun = ac_first(bits, pos, ac, blk, ss, se, al, eobrun)
                else:
                    pos, eobrun = ac_refine(bits, pos, ac, blk, ss, se, al, eobrun)
                if pos > end:
                    raise ValueError("the scan data ends in the middle of a block")
            unit += 1
    return end_pos


def to_planes(frame, coefs):
    # Once every scan is in: dequantize each block, inverse DCT it, and lay it in its plane.
    width, height, comps = frame
    hmax, vmax = max(c["h"] for c in comps), max(c["v"] for c in comps)
    mcux, mcuy = -(-width // (8 * hmax)), -(-height // (8 * vmax))
    planes = []
    for c in comps:
        if c["id"] not in coefs:
            raise ValueError(f"component {c['id']} is in the frame but in no scan")
        q, blocks = coefs[c["id"]]
        bw, (cbw, cbh) = mcux * c["h"], own_blocks(c, width, height, hmax, vmax)
        inside = [b for b in blocks if b % bw < cbw and b // bw < cbh]
        if len(inside) != cbw * cbh:
            raise ValueError(f"the scans never reach every block of component {c['id']}")
        plane = [bytearray(cbw * 8) for _ in range(cbh * 8)]
        for b in inside:
            zz = blocks[b]
            coef = [0] * 64
            for k in range(64):
                if zz[k]:
                    coef[ZIGZAG[k]] = zz[k] * q[k]
            samples = idct(coef)
            x0, y0 = b % bw * 8, b // bw * 8
            for r in range(8):
                plane[y0 + r][x0:x0 + 8] = bytes(samples[8 * r:8 * r + 8])
        planes.append((c, plane))
    return planes


def stretch(s, fancy=True):
    # Fancy upsampling, as libjpeg does by default: each new sample is 3/4 the nearer old one
    # and 1/4 the next one out, with the edge sample repeated.
    s = list(s)
    if not fancy:
        return [v for b in s for v in (b, b)]
    return [v for a, b, c in zip(s[:1] + s[:-1], s, s[1:] + s[-1:]) for v in ((3 * b + a) / 4, (3 * b + c) / 4)]


def from_ycc(y, cb, cr):
    # JFIF's inverse, the same equations libjpeg uses, rounded and clamped to 0..255.
    return ([min(max(int(a + 1.402 * (r - 128) + 0.5), 0), 255) for a, r in zip(y, cr)],
            [min(max(int(a - 0.344136 * (b - 128) - 0.714136 * (r - 128) + 0.5), 0), 255) for a, b, r in zip(y, cb, cr)],
            [min(max(int(a + 1.772 * (b - 128) + 0.5), 0), 255) for a, b in zip(y, cb)])


def to_rgb(frame, planes, is_rgb, ycck=False):
    width, height, comps = frame
    hmax, vmax = max(c["h"] for c in comps), max(c["v"] for c in comps)
    flat = []
    for c, plane in planes:
        cw, ch = -(-width * c["h"] // hmax), -(-height * c["v"] // vmax)
        rows = [list(r[:cw]) for r in plane[:ch]]
        # libjpeg copies samples instead when halved width leaves 2 or fewer; see DOCS.md.
        fancy = hmax // c["h"] != 2 or cw > 2
        sx, sy = hmax // c["h"], vmax // c["v"]
        if sx > 2 or sy > 2:
            # libjpeg blends only at 2x; any other ratio, 4:1:1 above all, repeats each sample.
            rows = [[v for v in r for _ in range(sx)] for r in rows for _ in range(sy)]
        else:
            if sx == 2:
                rows = [stretch(r, fancy) for r in rows]
            if sy == 2:
                rows = list(zip(*(stretch(col, fancy) for col in zip(*rows))))
        flat.append([v for r in rows[:height] for v in r[:width]])
    rgb = bytearray(3 * width * height)
    if len(flat) == 1:
        rgb[0::3] = rgb[1::3] = rgb[2::3] = bytes(flat[0])
        return bytes(rgb)
    if len(flat) == 4:
        # Adobe stores CMYK inverted, 255 - C, and readers assume it, marker or not, as Pillow does.
        # Ink darkens by multiplying, as Pillow converts it: R = (255 - C) * (255 - K) / 255.
        light = [[min(max(int(v + 0.5), 0), 255) for v in plane] for plane in flat]
        if ycck:
            # YCCK holds C, M and Y as if they were R, G and B, in YCbCr; libjpeg takes each from 255.
            light[:3] = [[255 - v for v in plane] for plane in from_ycc(*flat[:3])]
        for c in range(3):
            rgb[c::3] = bytes((a * k + 127) // 255 for a, k in zip(light[c], light[3]))
        return bytes(rgb)
    if is_rgb:
        for c, plane in enumerate(flat):
            rgb[c::3] = bytes(min(max(int(v + 0.5), 0), 255) for v in plane)
        return bytes(rgb)
    for c, plane in enumerate(from_ycc(*flat)):
        rgb[c::3] = bytes(plane)
    return bytes(rgb)


def exif_orientation(body):
    # Tag 0x0112 of the first IFD in an APP1 "Exif" segment, 1 to 8; a broken or missing one counts as 1.
    tiff = body[6:]
    order = {b"II": "little", b"MM": "big"}.get(tiff[:2])
    if body[:6] != b"Exif\0\0" or order is None or len(tiff) < 8:
        return 1
    num = lambda at, n: int.from_bytes(tiff[at:at + n], order)
    ifd = num(4, 4)
    for at in range(ifd + 2, min(ifd + 2 + 12 * num(ifd, 2), len(tiff) - 11), 12):
        if num(at, 2) == 0x0112 and num(at + 2, 2) == 3:
            value = num(at + 8, 2)
            return value if 1 <= value <= 8 else 1
    return 1


def turn_upright(width, height, rgb, orientation):
    # Turns stored pixels the way a viewer shows them: 5 to 8 swap rows and columns, then each may flip.
    rows = [[rgb[i:i + 3] for i in range(y * 3 * width, (y + 1) * 3 * width, 3)] for y in range(height)]
    if orientation >= 5:
        rows, width, height = [list(r) for r in zip(*rows)], height, width
    turn = (orientation - 1) % 4
    if turn in (1, 2):
        rows = [r[::-1] for r in rows]
    if turn in (2, 3):
        rows = rows[::-1]
    return width, height, b"".join(p for r in rows for p in r)


def quality(data):
    # The IJG quality whose tables are nearest the file's, and whether they match it exactly.
    if data[:2] != b"\xff\xd8":
        raise ValueError("not a JPEG: it does not start with SOI (FF D8)")
    qt, pos = {}, 2
    while pos + 4 <= len(data) and data[pos] == 0xFF and data[pos + 1] not in (0xDA, 0xD9):
        n = int.from_bytes(data[pos + 2:pos + 4], "big")
        if data[pos + 1] == 0xDB:
            read_tables(0xDB, data[pos + 4:pos + 2 + n], qt, {})
        pos += 2 + n
    if 0 not in qt:
        raise ValueError("no quantization table before the first scan")
    off = {}
    for q in range(1, 101):
        # The file holds its tables in zigzag order; ours are row by row.
        tables = [[t[i] for i in ZIGZAG] for t in quant_tables(q)]
        off[q] = sum(abs(a - b) for slot in (0, 1) if slot in qt for a, b in zip(qt[slot], tables[slot]))
    best = min(off, key=lambda q: (off[q], -q))
    return best, off[best] == 0


def fit(rgb, width, height, budget, **options):
    # The highest quality whose file is at most budget bytes, by halving 1..100: seven encodes, not a hundred.
    # Size only nearly always grows with quality, so a higher one that also fits can be missed by a byte or two.
    low, high, best = 1, 100, None
    while low <= high:
        q = (low + high) // 2
        packed = encode(rgb, width, height, q, **options)
        if len(packed) <= budget:
            low, best = q + 1, (q, packed)
        else:
            high = q - 1
    if best is None:
        raise ValueError(f"even quality 1 takes more than {budget} bytes")
    return best


def decode(data, upright=False):
    # Returns width, height and the RGB pixels, row by row, of a baseline or progressive JPEG.
    # Anything else is refused with a ValueError. upright=True applies the EXIF orientation, as viewers do.
    data = bytes(data)
    orientation = None
    if data[:2] != b"\xff\xd8":
        raise ValueError("not a JPEG: it does not start with SOI (FF D8)")
    qt, huff, arith, frame, coefs, scans, interval, pos, transform, jfif = {}, {}, {}, None, {}, 0, 0, 2, None, False
    while True:
        if pos >= len(data):
            raise ValueError("the file ends before the EOI marker")
        if data[pos] != 0xFF:
            raise ValueError(f"expected a marker at byte {pos}, found 0x{data[pos]:02X}")
        while pos < len(data) and data[pos] == 0xFF:
            pos += 1
        if pos >= len(data):
            raise ValueError("the file ends before the EOI marker")
        marker, start = data[pos], pos - 1
        pos += 1
        if marker == 0xD9:
            break
        if marker in REFUSED:
            raise ValueError(f"{REFUSED[marker]} JPEGs are not supported, only sequential and progressive DCT ones")
        if marker not in (0xC0, 0xC1, 0xC2, 0xC4, 0xC9, 0xCA, 0xCC, 0xDA, 0xDB, 0xDD, 0xFE) and not 0xE0 <= marker <= 0xEF:
            raise ValueError(f"unknown marker 0xFF{marker:02X} at byte {start}")
        n = int.from_bytes(data[pos:pos + 2], "big")
        if n < 2 or pos + n > len(data):
            raise ValueError(f"the segment at byte {start} runs past the end of the file")
        body, pos = data[pos + 2:pos + n], pos + n
        if marker in (0xDB, 0xC4):
            read_tables(marker, body, qt, huff)
        elif marker == 0xE0 and body[:5] == b"JFIF\0":
            jfif = True
        elif marker == 0xEE and body[:5] == b"Adobe" and len(body) >= 12:
            transform = body[11]  # 0 means the three components are R, G and B, not YCbCr
        elif marker == 0xE1 and body[:6] == b"Exif\0\0" and orientation is None:
            orientation = exif_orientation(body)
        elif marker == 0xDD:
            if len(body) != 2:
                raise ValueError("the DRI segment has the wrong length")
            interval = int.from_bytes(body, "big")
        elif marker == 0xCC:
            # DAC: per table, DC's L and U (low and high nibble) or AC's K. Unset ones keep 0, 1 and 5.
            if len(body) % 2:
                raise ValueError("the DAC segment has the wrong length")
            for i in range(0, len(body), 2):
                tc, tb, cs = body[i] >> 4, body[i] & 15, body[i + 1]
                if tc > 1 or tb > 3 or (tc == 0 and cs & 15 > cs >> 4) or (tc == 1 and not 1 <= cs <= 63):
                    raise ValueError(f"the DAC segment's entry {body[i]:02X} {cs:02X} is not valid")
                arith[tc, tb] = cs if tc else (cs & 15, cs >> 4)
        elif marker in (0xC0, 0xC1, 0xC2, 0xC9, 0xCA):
            # SOF1 (extended) differs from baseline only in allowing 12 bits, which read_frame refuses.
            # SOF9 and SOF10 are SOF1 and SOF2 with arithmetic coding in place of Huffman.
            if frame:
                raise ValueError("the file has two frames")
            frame, progressive = read_frame(body), marker in (0xC2, 0xCA)
            coding = arith if marker in (0xC9, 0xCA) else None
        elif marker == 0xDA:
            if frame is None:
                raise ValueError("a scan comes before the frame header")
            pos = read_scan(data, pos, body, frame, qt, huff, interval, coefs, progressive, coding)
            scans += 1
    if not scans:
        raise ValueError("the file has no scan (SOS)")
    # libjpeg's guess: JFIF means YCbCr, else the Adobe transform, else components named R, G and B.
    # With four components, Adobe transform 2 means YCCK.
    is_rgb = not jfif and (transform == 0 if transform is not None else [c["id"] for c in frame[2]] == [82, 71, 66])
    picture = frame[0], frame[1], to_rgb(frame, to_planes(frame, coefs), is_rgb, transform == 2)
    return turn_upright(*picture, orientation) if upright and orientation not in (None, 1) else picture


def open_rgb(image):
    # A 16-bit grey PNG converts to white above 255, so keep its high byte, as libpng's strip_16 does.
    if image.mode.startswith("I"): image = image.point(lambda v: v * (1 / 256), "L")
    # JPEG has no alpha; a transparent pixel used to keep whatever colour sat under it, usually black.
    if image.mode in ("RGBA", "LA", "PA", "RGBa", "La") or "transparency" in image.info:
        from PIL import Image
        image = image.convert("RGBA")
        flat = Image.new("RGBA", image.size, "white")
        flat.alpha_composite(image)
        image = flat
    return image.convert("RGB")


if __name__ == "__main__":
    argv = sys.argv[1:]
    args = [a for i, a in enumerate(argv) if not a.startswith("-") and (i == 0 or argv[i - 1] not in ("-o", "-q", "--restart", "--size"))]
    if not args:
        sys.exit("usage: python jpeg.py IN.png [-o OUT.jpg] [-q 75] [--444] [--grey] [--optimize] [--progressive [--refine]] [--restart N] [--size BYTES]\n"
                 "       python jpeg.py -d IN.jpg [-o OUT.png]\n       python jpeg.py -i FILE.jpg ...")
    from PIL import Image  # only to read or write the PNG; the JPEG is all this file
    source = args[0]
    def output(ext):
        if "-o" not in argv: return source.rsplit(".", 1)[0] + ext
        if argv.index("-o") + 1 == len(argv): sys.exit("-o needs a file name after it")
        return argv[argv.index("-o") + 1]
    if "-i" in argv:
        # As ImageMagick's identify -verbose: the quality setting read back from the tables.
        bad = 0
        for name in args:
            try:
                q, exact = quality(open(name, "rb").read())
                print(f"{name}: quality {q}" if exact else f"{name}: nearest IJG quality {q}, but not its tables")
            except (OSError, ValueError) as e:
                print(f"{name}: {e}", file=sys.stderr)
                bad += 1
        sys.exit(1 if bad else 0)
    if "-d" in argv:
        out = output(".png")
        try:
            packed = open(source, "rb").read()
            width, height, rgb = decode(packed, upright=True)
        except (OSError, ValueError) as e:
            sys.exit(f"{source}: {e}")
        try:
            Image.frombytes("RGB", (width, height), rgb).save(out)
        except (OSError, ValueError) as e:
            sys.exit(f"{out}: {e}")
        print(f"{source}: {len(packed)} bytes -> {width}x{height}, {len(rgb)} bytes of pixels, written to {out}")
        sys.exit()
    out = output(".jpg")
    def number(flag, default):
        # A flag's value as a whole number; a missing or misspelt one is a usage error, not a traceback.
        if flag not in argv: return default
        value = argv[argv.index(flag) + 1] if argv.index(flag) + 1 < len(argv) else ""
        try: return int(value)
        except ValueError: sys.exit(f"{flag} takes a whole number, not {value!r}")
    quality, budget = number("-q", 75), number("--size", 0)
    if budget and "-q" in argv:
        sys.exit("give -q or --size, not both: --size picks the quality")
    try:
        image = open_rgb(Image.open(source))
        options = dict(subsample="--444" not in argv, optimize="--optimize" in argv, grey="--grey" in argv,
                       progressive="--progressive" in argv, refine="--refine" in argv, restart=number("--restart", 0))
        if budget:
            quality, packed = fit(image.tobytes(), image.width, image.height, budget, **options)
        else:
            packed = encode(image.tobytes(), image.width, image.height, quality, **options)
    except (OSError, ValueError) as e:
        sys.exit(f"{source}: {e}")
    try:
        open(out, "wb").write(packed)
    except OSError as e:
        sys.exit(f"{out}: {e}")
    raw = image.width * image.height * 3
    print(f"{source}: {image.width}x{image.height}, {raw} bytes of pixels -> {len(packed)} bytes "
          f"({raw / len(packed):.1f} to 1), quality {quality}, {'greyscale' if '--grey' in argv else '4:4:4' if '--444' in argv else '4:2:0'}"
          f"{', progressive' if '--progressive' in argv else ''}{', optimized tables' if '--optimize' in argv else ''}")
