#!/usr/bin/env python3
"""minihuffman - Huffman compression with a real file format.

Frequencies -> a Huffman tree -> code lengths -> canonical codes -> packed bits.
The container stores the code lengths (256 bytes), not the tree, so the decoder
rebuilds exactly the same codes from the same lengths. That is how DEFLATE and
most other Huffman formats do it, and it is why a Huffman file is self-describing
in a few hundred bytes.
"""

import heapq
import math
import sys

__all__ = ["HuffmanError", "code_lengths", "canonical_codes",
           "encode", "decode", "compress", "decompress", "MAGIC"]

MAGIC = b"HUF1"
MAX_BITS = 15                     # a code longer than this is refused, like DEFLATE


class HuffmanError(ValueError):
    """Data that cannot be compressed or decompressed as Huffman."""


# ----------------------------------------------------------------------
# building the code
# ----------------------------------------------------------------------

def code_lengths(frequencies):
    """Map symbol -> code length, by building the tree and measuring depths.

    The heap is keyed on (frequency, order) so the same input always produces
    the same tree: a compressor that is not deterministic is a nightmare to test.
    """
    symbols = [s for s, count in frequencies.items() if count > 0]
    if not symbols:
        return {}
    if len(symbols) == 1:
        # A single distinct byte still needs one bit per symbol, or the decoder
        # would have nothing to read.
        return {symbols[0]: 1}

    heap = [(frequencies[s], s, (s, None, None)) for s in symbols]
    heapq.heapify(heap)
    order = max(symbols) + 1

    while len(heap) > 1:
        left = heapq.heappop(heap)
        right = heapq.heappop(heap)
        node = (None, left[2], right[2])
        heapq.heappush(heap, (left[0] + right[0], order, node))
        order += 1

    lengths = {}

    def walk(node, depth):
        symbol, left, right = node
        if symbol is not None:
            lengths[symbol] = depth
            return
        walk(left, depth + 1)
        walk(right, depth + 1)

    walk(heap[0][2], 0)

    if max(lengths.values()) > MAX_BITS:
        return _limit_lengths(frequencies, lengths)
    return lengths


def _limit_lengths(frequencies, lengths):
    """Bring every code inside MAX_BITS, the way zlib does it.

    Plain Huffman has no length bound: a 98 KB Python source file produced a
    16-bit code for one symbol, which no 15-bit-limited decoder can read. The
    repair keeps the code complete (the Kraft sum stays exactly 1): codes that
    are too deep are counted, then pairs of the longest allowed codes are pushed
    one level deeper while one slot is reclaimed at the maximum length.
    """
    deepest = max(lengths.values())
    counts = [0] * (deepest + 2)
    for length in lengths.values():
        counts[length] += 1

    overflow = 0
    for bits in range(MAX_BITS + 1, deepest + 1):
        overflow += counts[bits]
        counts[bits] = 0
    counts[MAX_BITS] += overflow

    while overflow > 0:
        bits = MAX_BITS - 1
        while counts[bits] == 0:
            bits -= 1
            if bits <= 0:
                raise HuffmanError("cannot fit the alphabet into %d bits" % MAX_BITS)
        counts[bits] -= 1
        counts[bits + 1] += 2
        counts[MAX_BITS] -= 1
        overflow -= 2

    ordered = sorted((s for s in frequencies if frequencies[s] > 0),
                     key=lambda s: (frequencies[s], s))
    result = {}
    index = 0
    for bits in range(MAX_BITS, 0, -1):
        for _ in range(counts[bits]):
            if index >= len(ordered):
                break
            result[ordered[index]] = bits
            index += 1
    if index != len(ordered):
        raise HuffmanError("length limiting lost %d symbols" % (len(ordered) - index))
    return result


def canonical_codes(lengths):
    """Assign codes from lengths alone, so a decoder needs only the lengths.

    Sort by (length, symbol) and hand out increasing numbers: shorter codes get
    the low values, and the result is prefix-free by construction.
    """
    ordered = sorted(lengths.items(), key=lambda item: (item[1], item[0]))
    codes = {}
    code = 0
    previous_length = 0
    for symbol, length in ordered:
        code <<= (length - previous_length)
        codes[symbol] = (code, length)
        code += 1
        previous_length = length
    return codes


def _check_lengths(lengths):
    for symbol, length in lengths.items():
        if not 1 <= length <= MAX_BITS:
            raise HuffmanError("symbol %d has a code length of %d (allowed 1..%d)"
                               % (symbol, length, MAX_BITS))


# ----------------------------------------------------------------------
# bits in, bits out
# ----------------------------------------------------------------------

def encode(data, codes):
    """Pack the code bits for `data`. Returns (bytes, number of bits used).

    The bits are built as one string and converted once. The obvious version -
    shift an integer per bit - is far slower in Python, and that was
    measurable: 1 MB took 81 seconds before this.
    """
    if not data:
        return b"", 0

    bitstrings = {}
    for symbol, (code, length) in codes.items():
        bitstrings[symbol] = format(code, "0%db" % length)

    pieces = []
    for byte in data:
        piece = bitstrings.get(byte)
        if piece is None:
            raise HuffmanError("symbol %d has no code" % byte)
        pieces.append(piece)

    bits = "".join(pieces)
    used = len(bits)
    padded = bits + "0" * ((-used) % 8)

    # Eight characters at a time. Converting the whole bit string to one integer
    # first is what the previous version did, and that conversion is quadratic in
    # the number of digits: 1 MB never finished.
    payload = bytes(int(padded[index:index + 8], 2) for index in range(0, len(padded), 8))
    return payload, used


def decode(payload, bit_count, codes):
    """Read `bit_count` bits back into symbols.

    Decoding looks at the next MAX_BITS bits and does one dictionary lookup,
    instead of trying every code length in turn. Building that table costs
    exactly 2**MAX_BITS entries because the codes are complete, and it turns
    decoding from "one shift per bit on a huge integer" (quadratic, and an
    earlier version took 11 seconds for 200 KB) into one lookup per symbol.
    """
    if bit_count == 0:
        return b""

    table = {}
    for symbol, (code, length) in codes.items():
        shift = MAX_BITS - length
        base = code << shift
        for suffix in range(1 << shift):
            table[base | suffix] = (symbol, length)

    total_bytes = len(payload)
    if bit_count > total_bytes * 8:
        raise HuffmanError("the payload is %d bits but %d were promised"
                           % (total_bytes * 8, bit_count))

    out = bytearray()
    buffer = 0
    buffered = 0
    position = 0
    consumed = 0

    while consumed < bit_count:
        while buffered < MAX_BITS and position < total_bytes:
            buffer = (buffer << 8) | payload[position]
            position += 1
            buffered += 8

        if buffered >= MAX_BITS:
            probe = buffer >> (buffered - MAX_BITS)
        else:
            probe = buffer << (MAX_BITS - buffered)

        entry = table.get(probe)
        if entry is None:
            raise HuffmanError("no code matches the next bits: the data is corrupt")

        symbol, length = entry
        if consumed + length > bit_count:
            raise HuffmanError("the data ends in the middle of a code")

        out.append(symbol)
        consumed += length
        buffered -= length
        buffer &= (1 << buffered) - 1 if buffered else 0

    return bytes(out)


# ----------------------------------------------------------------------
# the container
# ----------------------------------------------------------------------

def compress(data):
    """bytes -> a self-contained Huffman file."""
    frequencies = {}
    for byte in data:
        frequencies[byte] = frequencies.get(byte, 0) + 1

    lengths = code_lengths(frequencies)
    _check_lengths(lengths)
    codes = canonical_codes(lengths)

    payload, bit_count = encode(data, codes)

    table = bytearray(256)
    for symbol, length in lengths.items():
        table[symbol] = length

    header = MAGIC + len(data).to_bytes(8, "big") + bit_count.to_bytes(8, "big")
    return header + bytes(table) + payload


def decompress(blob):
    """A Huffman file -> the original bytes."""
    if len(blob) < len(MAGIC) + 16 + 256:
        raise HuffmanError("file is too short to be a Huffman file")
    if blob[:len(MAGIC)] != MAGIC:
        raise HuffmanError("not a Huffman file (bad magic)")

    offset = len(MAGIC)
    original_size = int.from_bytes(blob[offset:offset + 8], "big")
    bit_count = int.from_bytes(blob[offset + 8:offset + 16], "big")
    offset += 16

    table = blob[offset:offset + 256]
    offset += 256

    lengths = {symbol: length for symbol, length in enumerate(table) if length}
    _check_lengths(lengths)
    codes = canonical_codes(lengths)

    data = decode(blob[offset:], bit_count, codes)
    if len(data) != original_size:
        raise HuffmanError("expected %d bytes but decoded %d" % (original_size, len(data)))
    return data


# ----------------------------------------------------------------------
# command line
# ----------------------------------------------------------------------

def _usage(stream=sys.stdout):
    print("usage: huffman.py compress IN OUT | decompress IN OUT | stats IN",
          file=stream)


def main(argv):
    if len(argv) < 2:
        _usage(sys.stderr)
        return 2

    command = argv[1]

    try:
        if command == "compress" and len(argv) == 4:
            with open(argv[2], "rb") as handle:
                data = handle.read()
            blob = compress(data)
            with open(argv[3], "wb") as handle:
                handle.write(blob)
            ratio = len(blob) / len(data) if data else 0
            print("%d bytes -> %d bytes (%.1f%%)" % (len(data), len(blob), ratio * 100))
            return 0

        if command == "decompress" and len(argv) == 4:
            with open(argv[2], "rb") as handle:
                blob = handle.read()
            data = decompress(blob)
            with open(argv[3], "wb") as handle:
                handle.write(data)
            print("%d bytes -> %d bytes" % (len(blob), len(data)))
            return 0

        if command == "stats" and len(argv) == 3:
            with open(argv[2], "rb") as handle:
                data = handle.read()
            if not data:
                print("empty file")
                return 0
            frequencies = {}
            for byte in data:
                frequencies[byte] = frequencies.get(byte, 0) + 1
            lengths = code_lengths(frequencies)
            codes = canonical_codes(lengths)
            bits = sum(frequencies[s] * codes[s][1] for s in frequencies)
            entropy = 0.0
            for count in frequencies.values():
                probability = count / len(data)
                entropy -= probability * math.log2(probability)
            blob = compress(data)
            print("%d bytes, %d distinct symbols" % (len(data), len(frequencies)))
            print("average code length: %.3f bits per symbol" % (bits / len(data)))
            print("entropy:             %.3f bits per symbol" % entropy)
            print("compressed:          %d bytes (%.1f%% of the original)" % (len(blob), 100 * len(blob) / len(data)))
            return 0

    except OSError as err:
        print("huffman: %s" % err, file=sys.stderr)
        return 2
    except HuffmanError as err:
        print("huffman: %s" % err, file=sys.stderr)
        return 1

    _usage(sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
