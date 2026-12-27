# mini-huffman

Huffman compression in one Python file, with a real file format: frequencies to
a tree, tree to code lengths, lengths to canonical codes, codes to packed bits,
and a decoder that needs nothing but the file itself.

```
$ python3 huffman.py compress /usr/lib/python3.10/json/decoder.py out.huf
12473 bytes -> 7404 bytes (59.4%)
$ python3 huffman.py decompress out.huf back.py
7404 bytes -> 12473 bytes
$ cmp /usr/lib/python3.10/json/decoder.py back.py && echo identical
identical
```

## What it does

- Builds a Huffman tree from byte frequencies and measures each symbol's depth.
- Turns depths into **canonical codes**, so the file only needs to store 256
  code lengths instead of the whole tree.
- Packs the bits, pads the last byte, and records the exact bit count.
- Decodes with a single table lookup per symbol.
- Refuses to produce a code longer than 15 bits, the limit DEFLATE uses, by
  repairing the tree the way zlib does.
- `compress`, `decompress` and `stats` from the command line.

## How it works

```
bytes -> frequencies -> Huffman tree -> code lengths -> canonical codes
      -> bit stream -> [magic | size | bit count | 256 length bytes | payload]
```

**The tree** is built by repeatedly merging the two least frequent nodes, which
gives the shortest codes to the most common bytes. The heap is keyed on
`(frequency, insertion order)` so the same input always produces the same tree:
a compressor that is not deterministic is impossible to test.

**Code lengths, not the tree, are what gets stored.** The file holds one byte per
symbol with its code length. The decoder rebuilds the codes from those lengths
alone, because canonical Huffman assigns them by sorting on `(length, symbol)` and
handing out increasing numbers. That is how DEFLATE does it, and it is why a
Huffman file is self-describing in 256 bytes instead of a serialised tree.

**Packing** joins the per-symbol bit strings and then converts eight characters at
a time. That sounds like a detail; it is the difference between 6 MB/s and
0.01 MB/s, and the bug section explains why.

**Decoding** builds a 32,768-entry table indexed by the next 15 bits. Because the
codes are complete, that table is always exactly that size, and decoding becomes
one lookup per output symbol.

## Run it

```bash
python3 huffman.py compress   input.bin output.huf
python3 huffman.py decompress output.huf restored.bin
python3 huffman.py stats      input.bin      # entropy vs what the code achieves
sh tests/run_tests.sh                        # 31 tests
```

```python
import huffman
blob = huffman.compress(open("input.bin", "rb").read())
data = huffman.decompress(blob)
```

No dependencies beyond the Python 3 standard library.

## Real output

Compressing real files on this machine, against `gzip -9` for scale:

| file | original | mini-huffman | ratio | gzip -9 | ratio | round-trip |
| --- | --- | --- | --- | --- | --- | --- |
| `json/decoder.py` | 12,473 | 7,404 | 59.4% | 3,611 | 29.0% | identical |
| `GPL-3` (licence text) | 35,147 | 20,528 | 58.4% | 12,136 | 34.5% | identical |
| `argparse.py` | 98,839 | 53,196 | 53.8% | 20,731 | 21.0% | identical |

How close the code gets to the theoretical limit:

```
$ python3 huffman.py stats /usr/lib/python3.10/argparse.py
98839 bytes, 87 distinct symbols
average code length: 4.283 bits per symbol
entropy:             4.242 bits per symbol
compressed:          53196 bytes (53.8% of the original)
```

4.283 against an entropy of 4.242: the code is within 0.04 bits per symbol of the
best any prefix code can do for these frequencies. There is nothing left to win
there, which is exactly why the ratio is still twice gzip's.

**Why gzip is twice as good:** Huffman only removes redundancy in *how often*
bytes appear. gzip runs LZ77 first, which removes redundancy in *repeated
sequences*, and on source code that is the bigger half of the job. A 4.24-bit
entropy means about 53% is all Huffman alone can ever reach here.

Speed and overhead:

| measurement | value |
| --- | --- |
| compress 1 MB of text | 159 ms (6.27 MB/s) |
| decompress 1 MB of text | 292 ms (3.43 MB/s) |
| header cost | 276 bytes, so a 1-byte file grows to 277 |

## Tests

31 tests in `tests/test_huffman.py`, run with `sh tests/run_tests.sh`:

- code lengths: single symbol, two symbols, a symbol twice as common as the
  others, zero counts, determinism, and closeness to entropy
- canonical codes: prefix-free, codes fit their lengths, shorter codes get lower
  values, same lengths give the same codes
- bit packing: bit count matches the codes, round-trip through bits, a symbol
  with no code is an error
- the container: empty file, one byte, one symbol repeated, all 256 symbols,
  text, random bytes, byte-identical output on a second run, and the fact that
  random data comes out bigger
- length limiting: 15-bit maximum, Kraft sum exactly 1.0, round-trip, and the
  most frequent symbol still getting the shortest code
- corrupt input: bad magic, truncated file, truncated payload, a wrong size in
  the header, and a code length over the limit

## Three bugs this caught in itself

**1. A real 98 KB file could not be compressed at all.** Plain Huffman has no
length bound, and `argparse.py` produced a 16-bit code for one symbol, which the
15-bit limit refused: `symbol 52 has a code length of 16`. The fix is zlib's
repair: count the codes that are too deep, clamp them, then repeatedly push two
codes one level deeper while reclaiming a slot at the maximum length. The result
still has a Kraft sum of exactly 1.0, so it is a complete prefix code, and
`argparse.py` now compresses to 53.8% and round-trips.

**2. Compressing 1 MB took 81 seconds.** The bit packer shifted an integer once
per bit. The fix was to build the bit string with one `join` and convert it to
bytes eight characters at a time. The *first* attempt at that fix converted the
whole multi-million-digit bit string to one integer, and that conversion is
quadratic: 1 MB never finished at all. The version that ships is linear, 6.3 MB/s.

**3. Decompressing 200 KB took 11 seconds.** Same shape of mistake: the decoder
read bits out of one huge integer, shifting it by a decreasing amount on every
bit, which is O(n^2). It now keeps a small rolling buffer and does one table
lookup per symbol: 3.4 MB/s, about 190 times faster.

The pattern in 2 and 3 is worth naming: both looked like clean, obvious code, and
both were quadratic in the input size in a way no small test would ever show. The
tests all passed at 880 bytes. It took measuring 200 KB and 1 MB to see it.

## Limits

- Static Huffman: one code per file, so a file whose statistics change (a text
  file with a large embedded image) does badly. Real formats switch codes per
  block.
- No LZ77 in front, which is the main reason the ratio is about twice gzip's.
- The header is a flat 276 bytes, which is a lot for small files; a real format
  would encode the lengths sparsely.
- 15-bit codes maximum, matching DEFLATE, and no mechanism to trade ratio for a
  smaller header.
- Pure Python, so megabytes per second rather than hundreds: the bit-level work
  is exactly what C is for.
- No checksum: a corrupted payload is caught only if the bit pattern stops
  matching a code, which is not the same as detecting corruption.

## What I learned

- Storing code lengths instead of the tree is the idea that makes a Huffman
  format small and self-describing, and canonical ordering is what makes it
  possible.
- The entropy calculation is not academic: it tells you when your code is done
  improving and the remaining gap is the algorithm's, not the implementation's.
  4.283 against 4.242 ended the tuning question immediately.
- Asymptotics bite silently in Python. Both performance bugs were invisible at
  the sizes the tests used, and both were quadratic in the input length. Measure
  at a size that matters before believing the implementation.
- A length limit is not a detail you add later: without it the compressor simply
  refuses real files, and the repair changes which symbols get which lengths, so
  it belongs in the code-length step where the Kraft sum can be kept exact.

## AI assistance

Built with an AI coding agent (Instinct), directed and reviewed by Amrithesh Mt:
the compressor, the file format, the tests and this README were produced in that
session, and every number above is copied from real runs of this code on real
files from this machine. It is not a copy of an existing implementation. The bugs
listed above were real failures hit while building it, kept in rather than tidied
away.
