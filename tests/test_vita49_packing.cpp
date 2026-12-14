//
// SPDX-License-Identifier: MIT
//

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>

#include <cstdint>
#include <cstring>
#include <vector>

#include "vita49-packing.h"

namespace {

// Reference packer: write each item left-justified in its field, with the
// remaining field bits (unused bits and tags) set to 'tag', per VITA 49.0
// section 6.1.6. Returns big-endian payload bytes, a whole number of words.
std::vector<uint8_t> pack(const std::vector<int32_t>& items, const vita49_layout& l, uint32_t tag,
                          unsigned* pad_bits) {
    std::vector<bool> bits;
    const size_t per_word = 32 / l.field_bits;
    for (size_t i = 0; i < items.size(); i++) {
        if (not l.link_efficient and i > 0 and i % per_word == 0)
            while (bits.size() % 32)
                bits.push_back(false);
        uint32_t field = ((uint32_t)items[i] & ((1u << l.item_bits) - 1)) << (l.field_bits - l.item_bits);
        field |= tag & ((1u << (l.field_bits - l.item_bits)) - 1);
        for (int b = (int)l.field_bits - 1; b >= 0; b--)
            bits.push_back((field >> b) & 1);
    }
    *pad_bits = (unsigned)((32 - bits.size() % 32) % 32);
    while (bits.size() % 32)
        bits.push_back(false);
    std::vector<uint8_t> out(bits.size() / 8, 0);
    for (size_t i = 0; i < bits.size(); i++)
        if (bits[i])
            out[i / 8] |= (uint8_t)(0x80 >> (i % 8));
    return out;
}

std::vector<int32_t> ramp(unsigned item_bits, size_t n) {
    // Covers the most negative and most positive values and everything between
    std::vector<int32_t> v;
    const int32_t        lo = -(1 << (item_bits - 1)), hi = (1 << (item_bits - 1)) - 1;
    for (size_t i = 0; i < n; i++)
        v.push_back(lo + (int32_t)(i % (size_t)(hi - lo + 1)));
    return v;
}

} // namespace

TEST_CASE("Unpacking 4 to 12 bit items round-trips", "[vita49]") {
    const unsigned item_bits = GENERATE(range(4u, 13u));
    const unsigned extra     = GENERATE(0u, 1u, 3u); // unused bits / tags right of the item
    const bool     link      = GENERATE(true, false);
    const size_t   n_items   = GENERATE(2u, 446u, 896u, 8193u);

    const vita49_layout l = {link, item_bits + extra, item_bits};
    REQUIRE(vita49_layout_problem(l) == nullptr);

    const auto     items = ramp(item_bits, n_items);
    unsigned       pad   = 0;
    const auto     bytes = pack(items, l, 0x7, &pad);
    const size_t   words = bytes.size() / 4;

    std::vector<int16_t> out(n_items + 64);
    const size_t n = vita49_unpack_items(bytes.data(), words, pad, l, out.data(), out.size());
    REQUIRE(n == n_items);
    for (size_t i = 0; i < n; i++) {
        INFO("item " << i);
        REQUIRE(out[i] == (int16_t)(items[i] * (1 << (16 - item_bits))));
    }
}

TEST_CASE("The Pad Bit Count limits the item count", "[vita49]") {
    // 12-bit link-efficient, 448 complex samples: 336 words exactly
    const vita49_layout l = {true, 12, 12};
    REQUIRE(vita49_item_count(336, 0, l) == 896);
    // 3 items of 12 bits need 2 words, 28 pad bits: two extra items unless the pad is known
    REQUIRE(vita49_item_count(2, 28, l) == 3);
    // processing-efficient 12-bit: two items per word, the last word holding one
    const vita49_layout pe = {false, 12, 12};
    REQUIRE(vita49_item_count(3, 0, pe) == 6);
    REQUIRE(vita49_item_count(3, 20, pe) == 5);
}

TEST_CASE("Known 12-bit link-efficient payload decodes", "[vita49]") {
    // First payload words of a captured 12-bit stream: ffe ffc 002 002 ffb ffd 003 fff
    const uint8_t payload[] = {0xff, 0xef, 0xfc, 0x00, 0x20, 0x02, 0xff, 0xbf, 0xfd, 0x00, 0x3f, 0xff};
    const vita49_layout l   = {true, 12, 12};
    int16_t             out[8];
    REQUIRE(vita49_unpack_items(payload, 3, 0, l, out, 8) == 8);
    const int16_t expect[] = {-2, -4, 2, 2, -5, -3, 3, -1};
    for (int i = 0; i < 8; i++)
        REQUIRE(out[i] == expect[i] * 16);
}

TEST_CASE("ci16_le is I then Q, little-endian", "[vita49]") {
    uint8_t b[4];
    vita49_put_ci16_le(b, (int16_t)0x1234, (int16_t)-2);
    REQUIRE(b[0] == 0x34);
    REQUIRE(b[1] == 0x12);
    REQUIRE(b[2] == 0xFE);
    REQUIRE(b[3] == 0xFF);
}

TEST_CASE("Pad Bit Count is read from the Class ID and cleared", "[vita49]") {
    // IF data with Stream ID and Class ID; Pad Bit Count 20 in the first Class ID word
    uint8_t pkt[16] = {0x18, 0xe0, 0x00, 0x04, 0, 0, 0, 1, (uint8_t)(20 << 3), 0x7c, 0x38, 0x6c, 0, 8, 0x22, 0x23};
    REQUIRE(vita49_pad_bit_count(pkt, sizeof pkt) == 20);
    vita49_clear_pad_bit_count(pkt, sizeof pkt);
    REQUIRE(pkt[8] == 0);
    REQUIRE(pkt[9] == 0x7c);
    // Without a Stream ID the Class ID is the second word
    uint8_t nosid[12] = {0x08, 0xe0, 0x00, 0x03, (uint8_t)(5 << 3), 0x7c, 0x38, 0x6c, 0, 0, 0, 0};
    REQUIRE(vita49_pad_bit_count(nosid, sizeof nosid) == 5);
    // Context packets always have a Stream ID
    uint8_t ctx[12] = {0x48, 0x00, 0x00, 0x03, 0, 0, 0, 0, (uint8_t)(3 << 3), 0, 0, 0};
    REQUIRE(vita49_pad_bit_count(ctx, sizeof ctx) == 3);
}

TEST_CASE("Unsupported layouts are reported", "[vita49]") {
    REQUIRE(vita49_layout_problem({true, 24, 24}) != nullptr);
    REQUIRE(vita49_layout_problem({true, 40, 12}) != nullptr);
    REQUIRE(vita49_layout_problem({true, 8, 12}) != nullptr);
    REQUIRE(vita49_layout_problem({false, 16, 16}) == nullptr);
}

TEST_CASE("Packing matches the reference packer and round-trips", "[vita49]") {
    const unsigned item_bits = GENERATE(range(1u, 17u));
    const bool     link      = GENERATE(true, false);
    const size_t   n_items   = GENERATE(1u, 2u, 896u, 961u);

    const vita49_layout l     = {link, item_bits, item_bits};
    const auto          items = ramp(item_bits, n_items);

    unsigned   ref_pad = 0;
    const auto ref     = pack(items, l, 0, &ref_pad);

    std::vector<uint32_t> words(ref.size() / 4 + 4, 0xFFFFFFFF);
    unsigned              pad = 99;
    const size_t          n_words =
        vita49_pack_items(items.data(), items.size(), l, words.data(), words.size(), &pad);
    REQUIRE(n_words * 4 == ref.size());
    REQUIRE(pad == ref_pad);
    REQUIRE(memcmp(words.data(), ref.data(), ref.size()) == 0);

    std::vector<int16_t> out(n_items);
    REQUIRE(vita49_unpack_items(words.data(), n_words, pad, l, out.data(), out.size()) == n_items);
    for (size_t i = 0; i < n_items; i++)
        REQUIRE(out[i] == (int16_t)(items[i] * (1 << (16 - item_bits))));
}

TEST_CASE("Packing refuses a buffer that is too small", "[vita49]") {
    const vita49_layout l        = {true, 12, 12};
    const int32_t       items[4] = {1, 2, 3, 4};
    uint32_t            out[1];
    unsigned            pad;
    REQUIRE(vita49_pack_items(items, 4, l, out, 1, &pad) == 0);
}

TEST_CASE("Reducing to fewer bits rounds, truncates and saturates", "[vita49]") {
    bool clipped = false;
    // 16 bits, no gain: unchanged
    REQUIRE(vita49_reduce(-32768, 16, 1.0, true, &clipped) == -32768);
    REQUIRE(vita49_reduce(12345, 16, 1.0, true, &clipped) == 12345);
    REQUIRE_FALSE(clipped);
    // MSB-aligned 12-bit values come back exactly
    for (int v = -2048; v < 2048; v++)
        REQUIRE(vita49_reduce((int16_t)(v * 16), 12, 1.0, true, &clipped) == v);
    REQUIRE_FALSE(clipped);
    // Rounding to nearest vs truncating toward minus infinity
    REQUIRE(vita49_reduce(23, 12, 1.0, true, &clipped) == 1);   // 1.4375
    REQUIRE(vita49_reduce(23, 12, 1.0, false, &clipped) == 1);
    REQUIRE(vita49_reduce(29, 12, 1.0, true, &clipped) == 2);   // 1.8125
    REQUIRE(vita49_reduce(29, 12, 1.0, false, &clipped) == 1);
    REQUIRE(vita49_reduce(-23, 12, 1.0, false, &clipped) == -2);
    REQUIRE_FALSE(clipped);
    // Rounding up at full scale saturates
    REQUIRE(vita49_reduce(32767, 12, 1.0, true, &clipped) == 2047);
    REQUIRE(clipped);
    // Gain: +6.02 dB doubles
    clipped = false;
    REQUIRE(vita49_reduce(1000, 16, 2.0, true, &clipped) == 2000);
    REQUIRE(vita49_reduce(20000, 16, 2.0, true, &clipped) == 32767);
    REQUIRE(clipped);
    clipped = false;
    REQUIRE(vita49_reduce(-20000, 4, 2.0, true, &clipped) == -8);
    REQUIRE(clipped);
}

TEST_CASE("Word count and item count are each other's inverse", "[vita49]") {
    const unsigned field = GENERATE(range(1u, 33u));
    const bool     link  = GENERATE(true, false);
    const vita49_layout l = {link, field, field < 16 ? field : 16u};
    for (size_t n = 1; n < 200; n++) {
        unsigned     pad;
        const size_t words = vita49_words_for(n, l, &pad);
        REQUIRE(pad < 32);
        REQUIRE(vita49_item_count(words, pad, l) == n);
    }
}

TEST_CASE("ci16_le reads back what was written", "[vita49]") {
    uint8_t b[4];
    int16_t i, q;
    vita49_put_ci16_le(b, -12345, 32767);
    vita49_get_ci16_le(b, &i, &q);
    REQUIRE(i == -12345);
    REQUIRE(q == 32767);
}

TEST_CASE("Pad Bit Count can be set in a written packet", "[vita49]") {
    uint8_t pkt[16] = {0x18, 0xe0, 0x00, 0x04, 0, 0, 0, 1, 0x00, 0xff, 0x54, 0x54, 0, 0, 0, 0};
    vita49_set_pad_bit_count(pkt, sizeof pkt, 24);
    REQUIRE(vita49_pad_bit_count(pkt, sizeof pkt) == 24);
    REQUIRE(pkt[9] == 0xff);
    vita49_set_pad_bit_count(pkt, sizeof pkt, 3);
    REQUIRE(vita49_pad_bit_count(pkt, sizeof pkt) == 3);
}
