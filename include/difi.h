/* DIFI (IEEE-ISTO Std 4900, version 1.3.0) on top of VITA 49.0.
 *
 * DIFI data and context packets are VITA 49 packets with a fixed choice of
 * fields. These helpers cover what differs for the one-way data classes: the
 * 27-word Signal Context packet (Table 4-13), the sample count granularity of
 * packets without padding (Table 4-9), and the units and fields that VITA 49.2,
 * which DIFI builds on, defines differently from VITA 49.0.
 *
 * Version, flow control and link establishment packets are not supported.
 */

#ifndef _DIFI_H
#define _DIFI_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>

#include <vrt/vrt_types.h>

#define DIFI_OUI 0x6A621E

/* Packet Class Codes (Table 4-1); higher codes are not signal data or context */
#define DIFI_STANDARD_DATA 0x0000
#define DIFI_STANDARD_CONTEXT 0x0001
#define DIFI_SAMPLE_COUNT_DATA 0x0002
#define DIFI_SAMPLE_COUNT_CONTEXT 0x0003

#define DIFI_CONTEXT_WORDS 27
#define DIFI_CONTEXT_FIELDS_WORD 8 /* first context field, after CIF 0 */
#define DIFI_MIN_CONTEXT_INTERVAL_MS 50 /* at most 20 context packets per second */
#define DIFI_MAX_IP_PACKET 9000

/* Reference points (section 4.3.1, word 9) */
#define DIFI_REFERENCE_POINT_AIR 15
#define DIFI_REFERENCE_POINT_FEED 25
#define DIFI_REFERENCE_POINT_RF 75
#define DIFI_REFERENCE_POINT_IF 100

/* Packet Class Code of a received packet, or -1 if it is not a DIFI packet.
 * All DIFI packets have a Stream ID and a Class ID. */
inline int difi_packet_class(const uint8_t* p, size_t nbytes) {
    if (nbytes < 16)
        return -1;
    const unsigned type = p[0] >> 4;
    if ((type != 1 and type != 4 and type != 6 and type != 7) or not(p[0] & 0x08))
        return -1;
    const uint32_t oui = (uint32_t)p[9] << 16 | (uint32_t)p[10] << 8 | p[11];
    if (oui != DIFI_OUI)
        return -1;
    return p[14] << 8 | p[15];
}

/* Samples per packet must be a multiple of this to fill whole 32-bit words
 * without padding, which Information Class 0x0000 requires (Table 4-9). */
inline uint32_t difi_sample_granularity(uint32_t bits) {
    uint32_t n = 1;
    while ((2 * bits * n) % 32)
        n++;
    return n;
}

/* Clear the Scaling Level of a received context packet. It shares a word with
 * the Reference Level, where VITA 49.0 has reserved bits that must be zero. */
inline void difi_clear_scaling_level(uint8_t* p, size_t nbytes) {
    if (nbytes < 32 or (p[0] >> 4) != 4)
        return;
    size_t w = 2 + 2; /* header, Stream ID, Class ID */
    if (p[1] & 0xC0)
        w += 1; /* integer-seconds timestamp */
    if (p[1] & 0x30)
        w += 2; /* fractional-seconds timestamp */
    const uint8_t cif = p[4 * w];
    if (not(cif & 0x01))
        return; /* no Reference Level */
    w += 1;
    w += (cif & 0x40) ? 1 : 0; /* Reference Point Identifier */
    for (uint8_t bit = 0x20; bit > 0x01; bit >>= 1)
        w += (cif & bit) ? 2 : 0; /* bandwidth, IF, RF, RF offset, IF band offset */
    if (4 * w + 4 <= nbytes)
        p[4 * w] = p[4 * w + 1] = 0;
}

/* Timestamp Adjustment: picoseconds in VITA 49.0, femtoseconds in VITA 49.2 */
inline int64_t difi_ps_to_fs(int64_t ps) {
    const int64_t limit = INT64_MAX / 1000;
    return (ps > limit ? limit : ps < -limit ? -limit : ps) * 1000;
}
inline int64_t difi_fs_to_ps(int64_t fs) {
    const int64_t r = fs % 1000;
    return fs / 1000 + (r >= 500 ? 1 : r <= -500 ? -1 : 0);
}

/* Reduce a context to the fields of a DIFI Signal Context packet, all of which
 * are mandatory. Fields the source does not have get the DIFI default. The
 * payload format is left to the caller, which knows the output format. */
inline void difi_set_context_fields(struct vrt_if_context* c) {
    const struct vrt_context_indicators had = c->has;

    memset(&c->has, 0, sizeof c->has);
    c->has.reference_point_identifier = true;
    c->has.bandwidth                  = true;
    c->has.if_reference_frequency     = true;
    c->has.rf_reference_frequency     = true;
    c->has.if_band_offset             = true;
    c->has.reference_level            = true;
    c->has.gain                       = true;
    c->has.sample_rate                = true;
    c->has.timestamp_adjustment       = true;
    c->has.timestamp_calibration_time = true;
    c->has.state_and_event_indicators = true;
    c->has.data_packet_payload_format = true;

    const uint32_t rp = had.reference_point_identifier ? c->reference_point_identifier : 0;
    if (rp != DIFI_REFERENCE_POINT_AIR and rp != DIFI_REFERENCE_POINT_FEED and rp != DIFI_REFERENCE_POINT_IF)
        c->reference_point_identifier = DIFI_REFERENCE_POINT_RF;

    /* Frequencies and rates are whole Hz */
    c->sample_rate            = std::round(c->sample_rate);
    c->bandwidth              = had.bandwidth ? std::round(c->bandwidth) : c->sample_rate;
    c->if_reference_frequency = had.if_reference_frequency ? std::round(c->if_reference_frequency) : 0;
    c->rf_reference_frequency = had.rf_reference_frequency ? std::round(c->rf_reference_frequency) : 0;
    c->if_band_offset         = had.if_band_offset ? std::round(c->if_band_offset) : 0;

    if (not had.reference_level)
        c->reference_level = 0;
    /* Reserved since DIFI 1.3, zero at the source */
    c->gain.stage1 = 0;
    c->gain.stage2 = 0;

    c->timestamp_adjustment = had.timestamp_adjustment ? difi_ps_to_fs(c->timestamp_adjustment) : 0;
    if (not had.timestamp_calibration_time)
        c->timestamp_calibration_time = 0;

    /* Only the calibrated time and the reference lock are conveyed */
    const struct vrt_state_and_event se = c->state_and_event_indicators;
    memset(&c->state_and_event_indicators, 0, sizeof c->state_and_event_indicators);
    c->state_and_event_indicators.has.calibrated_time = true;
    c->state_and_event_indicators.has.reference_lock  = true;
    c->state_and_event_indicators.calibrated_time =
        had.state_and_event_indicators and se.has.calibrated_time and se.calibrated_time;
    c->state_and_event_indicators.reference_lock =
        had.state_and_event_indicators and se.has.reference_lock and se.reference_lock;
}

#endif
