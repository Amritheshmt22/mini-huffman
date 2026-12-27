"""Tests for minihuffman: the code it builds, the bits it packs, and the file it
writes."""

import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import huffman
from huffman import HuffmanError, canonical_codes, code_lengths, compress, decompress


def is_prefix_free(codes):
    words = [format(code, "0%db" % length) for code, length in codes.values()]
    for a in words:
        for b in words:
            if a is not b and b.startswith(a):
                return False
    return True


class TestCodeLengths(unittest.TestCase):
    def test_single_symbol_gets_one_bit(self):
        self.assertEqual(code_lengths({65: 100}), {65: 1})

    def test_two_symbols_get_one_bit_each(self):
        self.assertEqual(code_lengths({65: 3, 66: 5}), {65: 1, 66: 1})

    def test_common_symbol_gets_a_shorter_code(self):
        # 'c' appears twice as often as either other symbol, so it must not get
        # a longer code.
        lengths = code_lengths({ord("a"): 1, ord("b"): 1, ord("c"): 2})
        self.assertEqual(lengths[ord("c")], 1)
        self.assertEqual(lengths[ord("a")], 2)
        self.assertEqual(lengths[ord("b")], 2)

    def test_empty_input(self):
        self.assertEqual(code_lengths({}), {})

    def test_zero_counts_are_ignored(self):
        self.assertEqual(code_lengths({65: 0, 66: 5}), {66: 1})

    def test_it_is_deterministic(self):
        frequencies = {i: (i % 7) + 1 for i in range(200)}
        self.assertEqual(code_lengths(frequencies), code_lengths(dict(frequencies)))

    def test_a_skewed_alphabet_is_close_to_its_entropy(self):
        # Fibonacci frequencies give the deepest tree for a small alphabet, and
        # the average code length should still be within one bit of entropy.
        frequencies = {0: 1, 1: 1, 2: 2, 3: 3, 4: 5, 5: 8, 6: 13, 7: 21}
        lengths = code_lengths(frequencies)
        total = sum(frequencies.values())
        average = sum(frequencies[s] * lengths[s] for s in frequencies) / total
        entropy = 0.0
        import math
        for count in frequencies.values():
            p = count / total
            entropy -= p * math.log2(p)
        self.assertLess(average, entropy + 1.0)
        self.assertGreaterEqual(average, entropy)


class TestLengthLimiting(unittest.TestCase):
    def test_a_skewed_alphabet_is_limited_to_fifteen_bits(self):
        frequencies = {index: 1 for index in range(90)}
        frequencies[0] = 10 ** 6
        frequencies[1] = 500000
        lengths = code_lengths(frequencies)
        self.assertLessEqual(max(lengths.values()), huffman.MAX_BITS)

    def test_the_limited_code_is_still_complete(self):
        frequencies = {index: 1 for index in range(200)}
        frequencies[7] = 10 ** 6
        lengths = code_lengths(frequencies)
        kraft = sum(2.0 ** -length for length in lengths.values())
        self.assertAlmostEqual(kraft, 1.0, places=9)

    def test_the_limited_code_round_trips(self):
        data = bytes(range(256)) * 4 + b"e" * 20000 + b"t" * 15000
        blob = compress(data)
        self.assertEqual(decompress(blob), data)

    def test_the_most_frequent_symbol_still_gets_the_shortest_code(self):
        frequencies = {index: 1 for index in range(60)}
        frequencies[3] = 10 ** 6
        lengths = code_lengths(frequencies)
        self.assertEqual(lengths[3], min(lengths.values()))


class TestCanonicalCodes(unittest.TestCase):
    def test_codes_are_prefix_free(self):
        lengths = code_lengths({i: (i * 3) % 11 + 1 for i in range(64)})
        self.assertTrue(is_prefix_free(canonical_codes(lengths)))

    def test_codes_fit_their_lengths(self):
        lengths = {0: 1, 1: 2, 2: 3, 3: 4}
        for symbol, (code, length) in canonical_codes(lengths).items():
            self.assertLess(code, 1 << length, "code for %d does not fit in %d bits" % (symbol, length))

    def test_same_lengths_give_the_same_codes(self):
        lengths = {5: 2, 9: 2, 1: 3}
        self.assertEqual(canonical_codes(lengths), canonical_codes(dict(lengths)))

    def test_shorter_codes_get_lower_values(self):
        codes = canonical_codes({0: 1, 1: 3, 2: 3})
        self.assertEqual(codes[0], (0, 1))


class TestBits(unittest.TestCase):
    def test_bit_count_matches_the_codes(self):
        data = b"aaabbc"
        codes = canonical_codes(code_lengths({ord("a"): 3, ord("b"): 2, ord("c"): 1}))
        payload, bits = huffman.encode(data, codes)
        self.assertEqual(bits, sum(codes[byte][1] for byte in data))
        self.assertEqual(len(payload), (bits + 7) // 8)

    def test_round_trip_through_bits(self):
        data = bytes(range(64)) * 3
        codes = canonical_codes(code_lengths({b: 1 for b in set(data)}))
        payload, bits = huffman.encode(data, codes)
        self.assertEqual(huffman.decode(payload, bits, codes), data)

    def test_a_symbol_with_no_code_is_an_error(self):
        codes = canonical_codes(code_lengths({ord("a"): 1}))
        with self.assertRaises(HuffmanError):
            huffman.encode(b"ab", codes)


class TestContainer(unittest.TestCase):
    def round_trip(self, data):
        blob = compress(data)
        self.assertEqual(decompress(blob), data)
        return blob

    def test_empty_file(self):
        blob = self.round_trip(b"")
        self.assertEqual(len(blob), 276)          # header and table, no payload

    def test_one_byte(self):
        self.round_trip(b"x")

    def test_one_symbol_repeated(self):
        self.round_trip(b"q" * 5000)

    def test_all_256_symbols(self):
        self.round_trip(bytes(range(256)) * 20)

    def test_text(self):
        self.round_trip(b"the quick brown fox jumps over the lazy dog\n" * 100)

    def test_random_bytes(self):
        random.seed(7)
        self.round_trip(bytes(random.randrange(256) for _ in range(4000)))

    def test_compressing_twice_gives_the_same_file(self):
        data = b"deterministic output matters\n" * 50
        self.assertEqual(compress(data), compress(data))

    def test_text_shrinks_and_random_data_does_not(self):
        text = b"the quick brown fox jumps over the lazy dog\n" * 100
        self.assertLess(len(compress(text)), len(text))

        random.seed(3)
        noise = bytes(random.randrange(256) for _ in range(4000))
        self.assertGreater(len(compress(noise)), len(noise) * 0.95)


class TestCorruptInput(unittest.TestCase):
    def test_bad_magic(self):
        blob = bytearray(compress(b"hello"))
        blob[0] = ord("X")
        with self.assertRaises(HuffmanError) as ctx:
            decompress(bytes(blob))
        self.assertIn("bad magic", str(ctx.exception))

    def test_too_short(self):
        with self.assertRaises(HuffmanError) as ctx:
            decompress(b"HUF1")
        self.assertIn("too short", str(ctx.exception))

    def test_truncated_payload(self):
        blob = compress(b"the quick brown fox jumps over the lazy dog\n" * 10)
        with self.assertRaises(HuffmanError):
            decompress(blob[:-20])

    def test_wrong_size_in_the_header(self):
        blob = bytearray(compress(b"hello world"))
        blob[4:12] = (999).to_bytes(8, "big")
        with self.assertRaises(HuffmanError) as ctx:
            decompress(bytes(blob))
        self.assertIn("expected 999", str(ctx.exception))

    def test_a_code_longer_than_fifteen_bits_is_refused(self):
        with self.assertRaises(HuffmanError):
            huffman._check_lengths({0: 16})


if __name__ == "__main__":
    unittest.main(verbosity=2)
