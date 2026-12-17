//
// SPDX-License-Identifier: MIT
//

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <cstdint>
#include <cstring>

#include <vrt/vrt_init.h>
#include <vrt/vrt_read.h>
#include <vrt/vrt_write.h>

#include "difi.h"

namespace {

uint32_t word(const uint32_t* buf, int i) {
    const uint8_t* p = (const uint8_t*)&buf[i];
    return (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3];
}

// A context as a vrt-iq-tools source sends it, with fields DIFI does not have
vrt_packet context() {
    vrt_packet p;
    vrt_init_packet(&p);
    p.header.packet_type                     = VRT_PT_IF_CONTEXT;
    p.header.has.class_id                    = true;
    p.header.tsm                             = VRT_TSM_COARSE;
    p.header.tsi                             = VRT_TSI_OTHER;
    p.header.tsf                             = VRT_TSF_REAL_TIME;
    p.fields.stream_id                       = 1;
    p.fields.class_id.oui                    = DIFI_OUI;
    p.fields.class_id.packet_class_code      = DIFI_STANDARD_CONTEXT;
    p.fields.integer_seconds_timestamp       = 1700000000;
    p.fields.fractional_seconds_timestamp    = 250000000000ULL;
    vrt_if_context& c                        = p.if_context;
    c.has.sample_rate                        = true;
    c.sample_rate                            = 1000000.4;
    c.has.rf_reference_frequency             = true;
    c.rf_reference_frequency                 = 868099999.7;
    c.has.rf_reference_frequency_offset      = true;
    c.rf_reference_frequency_offset          = 12.5;
    c.has.temperature                        = true;
    c.temperature                            = 40;
    c.has.gain                               = true;
    c.gain.stage1                            = 30;
    c.has.timestamp_adjustment               = true;
    c.timestamp_adjustment                   = -1234;
    c.has.state_and_event_indicators         = true;
    c.state_and_event_indicators.has.reference_lock = true;
    c.state_and_event_indicators.reference_lock     = true;
    c.state_and_event_indicators.has.over_range     = true;
    c.state_and_event_indicators.over_range         = true;
    return p;
}

} // namespace

TEST_CASE("DIFI sample granularity is Table 4-9", "[difi]") {
    const uint32_t expected[] = {4, 16, 8, 16, 2, 16, 8, 16, 4, 16, 8, 16, 1};
    for (uint32_t bits = 4; bits <= 16; bits++)
        CHECK(difi_sample_granularity(bits) == expected[bits - 4]);
}

TEST_CASE("DIFI timestamp adjustment units", "[difi]") {
    CHECK(difi_ps_to_fs(-1234) == -1234000);
    CHECK(difi_fs_to_ps(-1234000) == -1234);
    CHECK(difi_fs_to_ps(1499) == 1);
    CHECK(difi_fs_to_ps(1500) == 2);
    CHECK(difi_fs_to_ps(-1500) == -2);
    CHECK(difi_ps_to_fs(INT64_MAX) > 0);
    CHECK(difi_ps_to_fs(INT64_MIN) < 0);
}

TEST_CASE("DIFI context packet has the 27-word layout", "[difi]") {
    vrt_packet p = context();
    difi_set_context_fields(&p.if_context);
    p.if_context.data_packet_payload_format.packing_method          = VRT_PM_LINK_EFFICIENT;
    p.if_context.data_packet_payload_format.real_or_complex         = VRT_ROC_COMPLEX_CARTESIAN;
    p.if_context.data_packet_payload_format.data_item_format        = VRT_DIF_SIGNED_FIXED_POINT;
    p.if_context.data_packet_payload_format.item_packing_field_size = 7;
    p.if_context.data_packet_payload_format.data_item_size          = 7;

    uint32_t buf[64];
    REQUIRE(vrt_write_packet(&p, buf, 64, true) == DIFI_CONTEXT_WORDS);
    CHECK(difi_packet_class((const uint8_t*)buf, sizeof buf) == DIFI_STANDARD_CONTEXT);
    CHECK(word(buf, 0) == 0x49E0001Bu);
    CHECK(word(buf, 2) == 0x006A621Eu);
    CHECK(word(buf, 3) == 0x00000001u);
    CHECK(word(buf, 7) == 0x7BB98000u);
    CHECK(word(buf, 8) == 75);                          // reference point
    CHECK(((uint64_t)word(buf, 9) << 32 | word(buf, 10)) == 1000000ULL << 20); // bandwidth defaults to the rate
    CHECK(((uint64_t)word(buf, 13) << 32 | word(buf, 14)) == 868100000ULL << 20);
    CHECK(word(buf, 17) == 0);                          // scaling and reference level
    CHECK(word(buf, 18) == 0);                          // gain
    CHECK((int64_t)((uint64_t)word(buf, 21) << 32 | word(buf, 22)) == -1234000);
    CHECK(word(buf, 24) == 0xA0020000u);                // time not calibrated, reference locked
    CHECK(word(buf, 25) == 0xA00001C7u);
    CHECK(word(buf, 26) == 0);
}

TEST_CASE("DIFI scaling level is cleared before reading", "[difi]") {
    vrt_packet p = context();
    const bool all_fields = GENERATE(true, false);
    if (all_fields)
        difi_set_context_fields(&p.if_context);
    p.if_context.has.reference_level = true;
    p.if_context.reference_level     = -20.5f;
    uint32_t      buf[64];
    const int32_t n = vrt_write_packet(&p, buf, 64, true);
    REQUIRE(n > 0);

    // Reference level word: 18th with the DIFI fields, else after RF and RF offset
    const int w = all_fields ? 17 : 12;
    REQUIRE((word(buf, w) >> 16) == 0);
    ((uint8_t*)&buf[w])[0] = 0xFA; // scaling -12 dBFS
    vrt_packet in;
    CHECK(vrt_read_packet(buf, n, &in, true) < 0);
    difi_clear_scaling_level((uint8_t*)buf, (size_t)n * 4);
    REQUIRE(vrt_read_packet(buf, n, &in, true) == n);
    CHECK(in.if_context.reference_level == -20.5f);
}

TEST_CASE("DIFI packets are told apart from VITA 49", "[difi]") {
    uint8_t p[44] = {};
    p[0]          = 0x49;
    p[9] = 0x6A, p[10] = 0x62, p[11] = 0x1E;
    p[15] = 4;
    CHECK(difi_packet_class(p, sizeof p) == 4);  // version packet
    CHECK(difi_packet_class(p, 12) == -1);       // too short
    p[0] = 0x41;
    CHECK(difi_packet_class(p, sizeof p) == -1); // no Class ID
    p[0]  = 0x49;
    p[11] = 0x1F;
    CHECK(difi_packet_class(p, sizeof p) == -1); // another OUI
}
