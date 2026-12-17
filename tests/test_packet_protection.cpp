//
// Copyright 2026 by Thomas Telkamp
//
// SPDX-License-Identifier: MIT
//

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>

#include <algorithm>
#include <cstdint>
#include <random>
#include <set>
#include <vector>

#include "packet-protection.h"

namespace {

using bytes = std::vector<uint8_t>;

constexpr size_t ROWS = 20, COLS = 2, N = ROWS * COLS, SENT = N + COLS;

// VITA 49 packet k: a size word, its number, and data
bytes inner(uint32_t k, size_t words = 30) {
    bytes p(words * 4);
    p[0] = 0x18;
    p[1] = (uint8_t)(0xE0 | (k & 15));
    p[2] = (uint8_t)(words >> 8);
    p[3] = (uint8_t)words;
    for (int i = 0; i < 4; i++)
        p[4 + i] = (uint8_t)(k >> (24 - 8 * i));
    std::mt19937 rng(k);
    for (size_t i = 8; i < p.size(); i++)
        p[i] = (uint8_t)rng();
    return p;
}

uint32_t number(const bytes& p) { return (uint32_t)p[4] << 24 | (uint32_t)p[5] << 16 | (uint32_t)p[6] << 8 | p[7]; }

// The packets of a number of blocks, as a SpectralNet sends them
std::vector<bytes> protect(size_t blocks, uint16_t first = 0, uint32_t from = 0, uint32_t first_seq = 0xFFF0) {
    std::vector<bytes> out;
    for (size_t b = 0; b < blocks; b++) {
        std::vector<bytes> parity(COLS, bytes(120, 0));
        for (size_t i = 0; i < SENT; i++) {
            const size_t row = i / COLS, col = i % COLS;
            bytes        p;
            if (row < ROWS) {
                p = inner(from + (uint32_t)(b * N + i));
                for (size_t k = 0; k < p.size(); k++)
                    parity[col][k] ^= p[k];
            } else
                p = parity[col];
            const uint32_t seq   = first_seq + (uint32_t)out.size();
            const uint16_t block = (uint16_t)(first + b);
            bytes h = {(uint8_t)(0x70 | seq >> 24), (uint8_t)(seq >> 16), (uint8_t)(seq >> 8), (uint8_t)seq, (uint8_t)(block >> 8), (uint8_t)block, (uint8_t)row,
                       (uint8_t)col, ROWS, COLS, 0, (uint8_t)(row ? p.size() : 0)};
            h.insert(h.end(), p.begin(), p.end());
            out.push_back(h);
        }
    }
    return out;
}

struct receiver {
    std::vector<bytes> got;
    packet_protection  pp{[this](const uint8_t* b, size_t n) { got.emplace_back(b, b + n); }};
    void               take(const bytes& p) {
        if (packet_protection_detect(p.data(), p.size()))
            pp.protected_packet(p.data(), p.size());
        else
            pp.other_packet(p.data(), p.size());
    }
    // All packets except the given ones, in order and unchanged
    bool has_all_but(size_t n, const std::set<uint32_t>& missing = {}) const {
        size_t i = 0;
        for (uint32_t k = 0; k < n; k++)
            if (not missing.count(k) and (i >= got.size() or got[i++] != inner(k)))
                return false;
        return i == got.size();
    }
};

} // namespace

TEST_CASE("packet protection: detection", "[protection]") {
    const auto s = protect(1);
    for (const bytes& p : s)
        CHECK(packet_protection_detect(p.data(), p.size()));
    const bytes plain = inner(0);
    CHECK_FALSE(packet_protection_detect(plain.data(), plain.size()));
    bytes p = s[3];
    p.pop_back();
    CHECK_FALSE(packet_protection_detect(p.data(), p.size()));
    for (const bytes& q : protect(1, 0, 0, 0x8FFFFF0)) // if the sequence number has 28 bits
        CHECK(packet_protection_detect(q.data(), q.size()));
    // DIFI packet of type 7, with a Class ID
    bytes d(108);
    const uint8_t header[] = {0x78, 0x60, 0, 27, 0, 0, 0, 1, 0, 0x6A, 0x62, 0x1E, 0, 0, 0, 5};
    std::copy(std::begin(header), std::end(header), d.begin());
    CHECK_FALSE(packet_protection_detect(d.data(), d.size()));
    CHECK_FALSE(packet_protection_detect(s[3].data(), 12));
}

TEST_CASE("packet protection: without loss nothing is delayed", "[protection]") {
    receiver r;
    size_t   data = 0;
    for (const bytes& p : protect(5, 65533)) { // the block number wraps
        data += p[6] < ROWS;
        r.take(p);
        REQUIRE(r.got.size() == data);
    }
    CHECK(r.has_all_but(5 * N));
    CHECK(r.pp.n_repaired + r.pp.n_missing + r.pp.n_unused == 0);
}

TEST_CASE("packet protection: repairs one packet per column", "[protection]") {
    const size_t lost = GENERATE(range((size_t)0, SENT)), run = GENERATE(1, 2);
    receiver     r;
    const auto   s = protect(4);
    for (size_t i = 0; i < s.size(); i++)
        if (i < SENT + lost or i >= SENT + lost + run)
            r.take(s[i]);
    r.pp.flush();
    CHECK(r.has_all_but(4 * N));
    CHECK(r.pp.n_missing == 0);
    const size_t last = std::min(lost + run, N);
    size_t       data = last > lost ? last - lost : 0;
    if (lost + run > SENT)
        data++; // the first packet of the next block
    CHECK(r.pp.n_repaired == data);
}

TEST_CASE("packet protection: two lost in a column", "[protection]") {
    receiver   r;
    const auto s = protect(4);
    for (size_t i = 0; i < s.size(); i++)
        if (i != SENT + 4 and i != SENT + 10 and i != SENT + 7) // column 0 twice, column 1 once
            r.take(s[i]);
    r.pp.flush();
    CHECK(r.has_all_but(4 * N, {(uint32_t)N + 4, (uint32_t)N + 10}));
    CHECK(r.pp.n_missing == 2);
    CHECK(r.pp.n_repaired == 1);
}

TEST_CASE("packet protection: lost packet and parity, and lost blocks", "[protection]") {
    receiver   r;
    const auto s = protect(8);
    for (size_t i = 0; i < s.size(); i++)
        if (i != 6 and i != N and not(i >= 3 * SENT and i < 5 * SENT))
            r.take(s[i]);
    r.pp.flush();
    std::set<uint32_t> missing = {6};
    for (uint32_t k = 3 * N; k < 5 * N; k++)
        missing.insert(k);
    CHECK(r.has_all_but(8 * N, missing));
    CHECK(r.pp.n_missing == missing.size());
}

TEST_CASE("packet protection: start and end inside a block", "[protection]") {
    receiver   r;
    const auto s = protect(3);
    for (size_t i = 15; i < 2 * SENT + 9; i++)
        r.take(s[i]);
    r.pp.flush();
    REQUIRE(r.got.size() == 2 * N + 9 - 15);
    CHECK(r.got.front() == inner(15));
    CHECK(r.got.back() == inner(2 * N + 8));
    CHECK(r.pp.n_missing + r.pp.n_repaired == 0);
}

TEST_CASE("packet protection: reordered and double packets", "[protection]") {
    receiver r;
    auto     s = protect(4);
    std::swap(s[5], s[6]);
    std::swap(s[SENT - 3], s[SENT]);         // last data packet after the first of the next block
    std::swap(s[2 * SENT - 1], s[2 * SENT]); // parity too
    for (const bytes& p : s) {
        r.take(p);
        if (number(bytes(p.begin() + 12, p.end())) % 7 == 0)
            r.take(p);
    }
    r.pp.flush();
    CHECK(r.has_all_but(4 * N));
    CHECK(r.pp.n_missing == 0);
}

TEST_CASE("packet protection: other packets keep their place", "[protection]") {
    receiver    r;
    const auto  s       = protect(3);
    const bytes context = {0x49, 0, 0, 1};
    for (size_t i = 0; i < s.size(); i++) {
        if (i == SENT + 12)
            r.take(context);
        if (i != SENT + 5)
            r.take(s[i]);
    }
    REQUIRE(r.got.size() == 3 * N + 1);
    CHECK(r.got[N + 12] == context);
    r.got.erase(r.got.begin() + N + 12);
    CHECK(r.has_all_but(3 * N));
}

TEST_CASE("packet protection: the encoder sends what a SpectralNet sends", "[protection]") {
    std::vector<bytes>        sent;
    packet_protection_encoder e([&](const uint8_t* b, size_t n) { sent.emplace_back(b, b + n); }, 0xFFF0, 65534);
    for (uint32_t k = 0; k < 5 * N; k++) {
        const bytes p = inner(k);
        e.data_packet(p.data(), p.size());
    }
    CHECK(sent == protect(5, 65534));
    CHECK(e.n_parity == 5 * COLS);
}

TEST_CASE("packet protection: packets of different sizes", "[protection]") {
    const size_t              lost = GENERATE(range((size_t)0, N));
    std::vector<bytes>        sent, want, got;
    packet_protection_encoder e([&](const uint8_t* b, size_t n) { sent.emplace_back(b, b + n); });
    for (uint32_t k = 0; k < 2 * N; k++) {
        want.push_back(inner(k, 8 + k * 7 % 23));
        e.data_packet(want.back().data(), want.back().size());
    }
    packet_protection d([&](const uint8_t* b, size_t n) { got.emplace_back(b, b + n); });
    for (size_t i = 0; i < sent.size(); i++) {
        REQUIRE(packet_protection_detect(sent[i].data(), sent[i].size()));
        if (i != SENT + lost)
            d.protected_packet(sent[i].data(), sent[i].size());
    }
    CHECK(got == want);
    CHECK(d.n_repaired == 1);
}

TEST_CASE("packet protection: switched off while packets are held", "[protection]") {
    receiver   r;
    const auto s = protect(1);
    for (size_t i = 0; i < 20; i++)
        if (i != 10)
            r.take(s[i]);
    for (uint32_t k = 20; k < 200; k++)
        r.take(inner(k));
    CHECK(r.has_all_but(200, {10}));
}

TEST_CASE("packet protection: the sender starts again", "[protection]") {
    receiver r;
    for (const bytes& p : protect(2, 500))
        r.take(p);
    for (const bytes& p : protect(2, 0, 2 * N))
        r.take(p);
    CHECK(r.has_all_but(4 * N));
    CHECK(r.pp.n_missing == 0);
}

TEST_CASE("packet protection: random loss", "[protection]") {
    std::mt19937                           rng(GENERATE(1u, 2u, 3u));
    std::uniform_real_distribution<double> u(0, 1);
    const size_t                           blocks = 300;
    const auto                             s      = protect(blocks);
    receiver                               r;
    std::set<uint32_t>                     missing;
    uint64_t                               repaired = 0;
    for (size_t b = 0; b < blocks; b++) {
        std::vector<uint32_t> lost[COLS];
        size_t                count[COLS] = {};
        for (size_t i = 0; i < SENT; i++) {
            const bool keep = u(rng) > 0.03 or (b == 0 and i == 0) or (b == blocks - 1);
            if (keep)
                r.take(s[b * SENT + i]);
            else {
                count[i % COLS]++;
                if (i < N)
                    lost[i % COLS].push_back((uint32_t)(b * N + i));
            }
        }
        for (size_t c = 0; c < COLS; c++) {
            if (count[c] > 1)
                missing.insert(lost[c].begin(), lost[c].end());
            else
                repaired += lost[c].size();
        }
    }
    r.pp.flush();
    CHECK(missing.size() > 20);
    CHECK(r.has_all_but(blocks * N, missing));
    CHECK(r.pp.n_missing == missing.size());
    CHECK(r.pp.n_repaired == repaired);
}
