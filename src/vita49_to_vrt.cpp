//
// Copyright 2026 by Thomas Telkamp
//
// SPDX-License-Identifier: MIT
//
// Receive a VITA 49.0 stream over UDP from another vendor's device and
// republish it as a vrt-iq-tools stream: 16-bit ci16_le samples in data
// packets of VRT_SAMPLES_PER_PACKET samples, on ZMQ. DIFI streams are
// recognized by their OUI, and the packet protection (forward error
// correction) of an RT Logic SpectralNet by its header.

#include <boost/format.hpp>
#include <boost/program_options.hpp>

#include <algorithm>
#include <chrono>
#include <csignal>
#include <cstring>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>

#include <zmq.h>

// VRT tools functions
#include "vrt-tools.h"
#include "vita49-packing.h"
#include "difi.h"
#include "packet-protection.h"

namespace po = boost::program_options;

static bool stop_signal_called = false;
void sig_int_handler(int) { stop_signal_called = true; }

// Seconds from the GPS epoch (1980-01-06) to the Unix epoch, without leap seconds
#define GPS_UNIX_OFFSET 315964800LL

// Longest gap that --zero-fill fills: 1 s
#define MAX_FILL_PS 1000000000000LL

static bool is_data_type(enum vrt_packet_type t) {
    return t == VRT_PT_IF_DATA_WITHOUT_STREAM_ID or t == VRT_PT_IF_DATA_WITH_STREAM_ID;
}

// Same set of context fields, apart from the RF reference frequency offset.
// vrt-iq-tools sources send the offset only while they measure it against
// the PPS, and its coming and going is not a change of the context.
static bool same_context_fields(struct vrt_context_indicators a, struct vrt_context_indicators b) {
    a.rf_reference_frequency_offset = false;
    b.rf_reference_frequency_offset = false;
    return memcmp(&a, &b, sizeof a) == 0;
}

int main(int argc, char* argv[]) {
    std::string bind_address, multicast, source;
    uint16_t    udp_port, instance, port;
    uint32_t    channel, rcvbuf;
    int         hwm, leap_seconds;
    uint64_t    stream_id_filter = 0;
    double      tolerance_us;

    po::options_description desc("Allowed options");
    // clang-format off
    desc.add_options()
        ("help", "help message")
        ("udp-port", po::value<uint16_t>(&udp_port)->default_value(50000), "UDP port of the incoming VITA 49 stream")
        ("bind", po::value<std::string>(&bind_address)->default_value("0.0.0.0"), "local address to receive on")
        ("multicast", po::value<std::string>(&multicast), "multicast group to join")
        ("source", po::value<std::string>(&source), "only accept packets from this sender IP address")
        ("stream-id", po::value<uint64_t>(&stream_id_filter), "incoming Stream ID to convert (default: the first one seen)")
        ("channel", po::value<uint32_t>(&channel)->default_value(0), "output channel (Stream ID 1<<channel)")
        ("gps-leap-seconds", po::value<int>(&leap_seconds)->default_value(18), "GPS-UTC offset, used when the stream has GPS timestamps")
        ("timestamp-tolerance", po::value<double>(&tolerance_us)->default_value(2), "timestamp deviation in us that is not taken as a gap, for sources with coarse timestamps; half a sample is always allowed")
        ("ignore-timestamps", "ignore the incoming timestamps: start at the host clock and count samples")
        ("zero-fill", "replace lost samples by zeros, so the output has no gaps (up to 1 s per gap), and report them with the sample loss indicator")
        ("rcvbuf", po::value<uint32_t>(&rcvbuf)->default_value(32u << 20), "UDP receive buffer size in bytes")
        ("progress", "periodically display short-term bandwidth")
        ("stats", "show statistics on exit")
        ("continue", "convert packets that fail VITA 49.0 validation if they can still be parsed")
        ("instance", po::value<uint16_t>(&instance)->default_value(0), "VRT ZMQ instance")
        ("port", po::value<uint16_t>(&port), "VRT ZMQ port")
        ("hwm", po::value<int>(&hwm)->default_value(10000), "VRT ZMQ HWM")
    ;
    // clang-format on
    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << boost::format("VITA 49 over UDP to VRT. %s") % desc << std::endl;
        std::cout << "This application receives a VITA 49.0 stream over UDP, unpacks 1 to 16 bit\n"
                     "signed fixed-point complex samples to 16-bit ci16_le, and publishes them as a\n"
                     "vrt-iq-tools stream with " << VRT_SAMPLES_PER_PACKET << " samples per packet. "
                     "Samples are MSB-aligned, so\n"
                     "a full-scale input stays full scale and the Reference Level still holds.\n"
                     "DIFI data and context packets are recognized by their OUI. Packets lost from an\n"
                     "RT Logic SpectralNet stream with packet protection are repaired where possible.\n"
                  << std::endl;
        return ~0;
    }

    const bool progress               = vm.count("progress") > 0;
    const bool stats                  = vm.count("stats") > 0;
    const bool continue_on_bad_packet = vm.count("continue") > 0;
    const bool filter_stream          = vm.count("stream-id") > 0;
    const bool ignore_timestamps      = vm.count("ignore-timestamps") > 0;
    const bool zero_fill              = vm.count("zero-fill") > 0;

    if (not(tolerance_us >= 0 and tolerance_us <= 1e6)) {
        std::cerr << "--timestamp-tolerance must be 0 to 1000000 us." << std::endl;
        return EXIT_FAILURE;
    }
    if (channel >= 32) {
        std::cerr << "Channel must be below 32." << std::endl;
        return EXIT_FAILURE;
    }

    // UDP input
    int sock = socket(AF_INET, SOCK_DGRAM, 0);
    if (sock < 0) {
        perror("socket");
        return EXIT_FAILURE;
    }
    int one = 1;
    setsockopt(sock, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
#ifdef SO_REUSEPORT
    setsockopt(sock, SOL_SOCKET, SO_REUSEPORT, &one, sizeof one);
#endif
    int rb = (int)rcvbuf;
    setsockopt(sock, SOL_SOCKET, SO_RCVBUF, &rb, sizeof rb);
    struct timeval tv = {0, 100000};
    setsockopt(sock, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof tv);

    struct sockaddr_in local = {};
    local.sin_family         = AF_INET;
    local.sin_port           = htons(udp_port);
    if (inet_pton(AF_INET, bind_address.c_str(), &local.sin_addr) != 1) {
        std::cerr << "Invalid bind address: " << bind_address << std::endl;
        return EXIT_FAILURE;
    }
    if (bind(sock, (struct sockaddr*)&local, sizeof local) < 0) {
        perror("bind");
        return EXIT_FAILURE;
    }
    if (vm.count("multicast")) {
        struct ip_mreq mreq = {};
        if (inet_pton(AF_INET, multicast.c_str(), &mreq.imr_multiaddr) != 1) {
            std::cerr << "Invalid multicast group: " << multicast << std::endl;
            return EXIT_FAILURE;
        }
        mreq.imr_interface.s_addr = htonl(INADDR_ANY);
        if (setsockopt(sock, IPPROTO_IP, IP_ADD_MEMBERSHIP, &mreq, sizeof mreq) < 0) {
            perror("IP_ADD_MEMBERSHIP");
            return EXIT_FAILURE;
        }
    }
    struct in_addr source_addr = {};
    if (vm.count("source") and inet_pton(AF_INET, source.c_str(), &source_addr) != 1) {
        std::cerr << "Invalid source address: " << source << std::endl;
        return EXIT_FAILURE;
    }

    // ZMQ output
    const uint16_t main_port = vm.count("port") ? port : DEFAULT_MAIN_PORT + MAX_CHANNELS * instance;
    void*          zmq_ctx   = zmq_ctx_new();
    void*          zmq_out   = zmq_socket(zmq_ctx, ZMQ_PUB);
    zmq_setsockopt(zmq_out, ZMQ_SNDHWM, &hwm, sizeof hwm);
    std::string bind_string = "tcp://*:" + std::to_string(main_port);
    if (zmq_bind(zmq_out, bind_string.c_str()) != 0) {
        std::cerr << "ZMQ bind to " << bind_string << " failed: " << zmq_strerror(zmq_errno()) << std::endl;
        return EXIT_FAILURE;
    }

    std::signal(SIGINT, &sig_int_handler);
    std::cout << "Receiving VITA 49 on UDP " << bind_address << ":" << udp_port << ", publishing VRT on "
              << bind_string << " as channel " << channel << ". Press Ctrl + C to stop." << std::endl;

    // Output data packet
    struct vrt_packet p;
    vrt_init_packet(&p);
    vrt_init_data_packet(&p);
    p.fields.stream_id = 1u << channel;
    std::vector<uint32_t> out_body(VRT_SAMPLES_PER_PACKET);
    p.body = out_body.data();
    size_t             out_fill = 0; // samples in out_body
    struct vrt_time_ps out_time = {};
    uint32_t           out_count = 0;

    // Incoming state
    static uint32_t       in_buf[16384];
    static uint32_t       work[16384];
    std::vector<int16_t>  items(16384 * 32); // enough for 1-bit items in the largest UDP payload
    bool                  have_stream = filter_stream;
    uint32_t              stream_id   = (uint32_t)stream_id_filter;
    struct vrt_if_context in_ctx      = {};
    bool                  have_ctx    = false;
    bool                  have_layout = false;
    struct vita49_layout  layout      = {};
    enum vrt_tsi          in_tsi      = VRT_TSI_NONE;
    int                   expect_count = -1;
    size_t                last_samps  = 0; // samples in the last data packet
    bool                  have_anchor   = false;
    struct vrt_time_ps    anchor_time   = {}; // time of sample 'anchor' samples ago
    uint64_t              since_anchor  = 0;  // samples received since anchor_time
    bool                  ctx_dirty   = false;
    // Events reported by the source since the last outgoing context packet
    bool                  over_range = false, sample_loss = false;
    bool                  warned_format = false, warned_tsf = false, warned_rate = false;
    bool                  reported_difi = false;

    // Statistics
    uint64_t n_in_data = 0, n_in_ctx = 0, n_invalid = 0, n_other = 0, n_lost = 0, n_discont = 0,
             n_no_ctx = 0, n_out = 0, n_samples = 0, n_dropped_samples = 0, n_filled = 0, n_fills = 0, n_late = 0;
    int64_t  max_deviation = 0; // largest timestamp deviation not taken as a gap, in ps

    auto start_time        = std::chrono::steady_clock::now();
    auto last_context      = start_time;
    auto last_update       = start_time;
    uint64_t last_update_samps = 0;

    // Start a fresh output packet after a gap, and make the gap visible
    // downstream as a skipped packet count.
    auto restart_output = [&]() {
        if (out_fill > 0 or n_out > 0)
            out_count++;
        n_dropped_samples += out_fill;
        out_fill = 0;
    };

    auto send_context = [&](const struct vrt_time_ps& t) {
        struct vrt_packet pc;
        vrt_init_packet(&pc);
        vrt_init_context_packet(&pc);
        pc.fields.stream_id                    = p.fields.stream_id;
        pc.fields.integer_seconds_timestamp    = (uint32_t)t.seconds;
        pc.fields.fractional_seconds_timestamp = t.frac_ps;

        const struct vrt_if_context& c                  = in_ctx;
        pc.if_context.context_field_change_indicator    = ctx_dirty;
        pc.if_context.bandwidth                         = c.has.bandwidth ? c.bandwidth : c.sample_rate;
        pc.if_context.sample_rate                       = c.sample_rate;
        pc.if_context.rf_reference_frequency            = c.has.rf_reference_frequency ? c.rf_reference_frequency : 0;
        pc.if_context.if_reference_frequency            = c.has.if_reference_frequency ? c.if_reference_frequency : 0;
        pc.if_context.if_band_offset                    = c.has.if_band_offset ? c.if_band_offset : 0;
        pc.if_context.reference_point_identifier        = c.has.reference_point_identifier ? c.reference_point_identifier : 0;
        pc.if_context.has.rf_reference_frequency_offset = c.has.rf_reference_frequency_offset;
        pc.if_context.rf_reference_frequency_offset     = c.rf_reference_frequency_offset;
        // MSB alignment keeps unit scale, so the source's reference level still holds
        pc.if_context.has.reference_level = c.has.reference_level;
        pc.if_context.reference_level     = c.reference_level;
        pc.if_context.gain.stage1         = c.has.gain ? c.gain.stage1 : 0;
        pc.if_context.gain.stage2         = c.has.gain ? c.gain.stage2 : 0;
        pc.if_context.has.temperature     = c.has.temperature;
        pc.if_context.temperature         = c.temperature;
        pc.if_context.timestamp_adjustment       = c.has.timestamp_adjustment ? c.timestamp_adjustment : 0;
        pc.if_context.timestamp_calibration_time = c.has.timestamp_calibration_time ? c.timestamp_calibration_time : 0;
        // The calibration time is in the same time scale as the timestamps
        if (in_tsi == VRT_TSI_GPS and pc.if_context.timestamp_calibration_time != 0)
            pc.if_context.timestamp_calibration_time += (uint32_t)(GPS_UNIX_OFFSET - leap_seconds);
        const struct vrt_state_and_event& se = c.state_and_event_indicators;
        pc.if_context.state_and_event_indicators.reference_lock =
            c.has.state_and_event_indicators and se.has.reference_lock and se.reference_lock;
        pc.if_context.state_and_event_indicators.calibrated_time =
            c.has.state_and_event_indicators and se.has.calibrated_time and se.calibrated_time;
        // Only present if the source reports them
        if (c.has.state_and_event_indicators) {
            struct vrt_state_and_event& out = pc.if_context.state_and_event_indicators;
            out.has.agc_or_mgc          = se.has.agc_or_mgc;
            out.agc_or_mgc              = se.agc_or_mgc;
            out.has.spectral_inversion  = se.has.spectral_inversion;
            out.spectral_inversion      = se.spectral_inversion;
            out.has.over_range          = se.has.over_range;
            out.over_range              = se.has.over_range and over_range;
            out.has.sample_loss         = se.has.sample_loss;
            out.sample_loss             = se.has.sample_loss and sample_loss;
        }
        if (zero_fill) {
            pc.if_context.state_and_event_indicators.has.sample_loss = true;
            pc.if_context.state_and_event_indicators.sample_loss     = sample_loss;
        }

        pc.header.packet_count = vrt_next_context_count(pc.fields.stream_id);
        uint32_t buffer[SIZE];
        int32_t  rv = vrt_write_packet(&pc, buffer, SIZE, true);
        if (rv < 0) {
            fprintf(stderr, "Failed to write context packet: %s\n", vrt_string_error(rv));
            return;
        }
        zmq_send(zmq_out, buffer, rv * 4, 0);
        ctx_dirty   = false;
        over_range  = false;
        sample_loss = false;
    };

    // Append n samples to the output, or zeros if iq is null, and send full packets
    auto output_samples = [&](const int16_t* iq, uint64_t n, double rate) {
        for (uint64_t i = 0; i < n; i++) {
            if (out_fill == 0)
                out_time = vrt_time_add_samples(anchor_time, since_anchor + i, rate);
            vita49_put_ci16_le((uint8_t*)&out_body[out_fill], iq ? iq[2 * i] : 0, iq ? iq[2 * i + 1] : 0);
            out_fill++;
            if (out_fill == VRT_SAMPLES_PER_PACKET) {
                p.header.packet_count                 = (uint8_t)(out_count % 16);
                p.fields.integer_seconds_timestamp    = (uint32_t)out_time.seconds;
                p.fields.fractional_seconds_timestamp = out_time.frac_ps;
                zmq_msg_t msg;
                zmq_msg_init_size(&msg, SIZE * 4);
                int32_t wrv = vrt_write_packet(&p, zmq_msg_data(&msg), SIZE, true);
                if (wrv < 0) {
                    fprintf(stderr, "Failed to write data packet: %s\n", vrt_string_error(wrv));
                    zmq_msg_close(&msg);
                } else {
                    zmq_msg_send(&msg, zmq_out, 0);
                    zmq_msg_close(&msg);
                }
                if (progress)
                    show_progress_stats(std::chrono::steady_clock::now(), &last_update, &last_update_samps,
                                        out_body.data(), VRT_SAMPLES_PER_PACKET, channel);
                out_count++;
                n_out++;
                out_fill = 0;
            }
        }
        since_anchor += n;
    };

    // Convert an incoming timestamp to the Unix-based time vrt-iq-tools uses
    auto to_unix = [&](uint32_t s, uint64_t ps) {
        struct vrt_time_ps t = {(int64_t)s, ps};
        if (in_tsi == VRT_TSI_GPS)
            t.seconds += GPS_UNIX_OFFSET - leap_seconds;
        return t;
    };

    // Time of an incoming packet. Returns false if it has no absolute time.
    auto packet_time = [&](const struct vrt_packet& in, double rate, struct vrt_time_ps* t) {
        if (ignore_timestamps or in.header.tsi == VRT_TSI_NONE)
            return false;
        if (in.header.tsf == VRT_TSF_REAL_TIME) {
            *t = to_unix(in.fields.integer_seconds_timestamp, in.fields.fractional_seconds_timestamp);
            return true;
        }
        if (in.header.tsf == VRT_TSF_SAMPLE_COUNT and rate > 0) {
            // Samples since the integer second
            *t = vrt_time_add_samples(to_unix(in.fields.integer_seconds_timestamp, 0),
                                      in.fields.fractional_seconds_timestamp, rate);
            return true;
        }
        return false;
    };

    // Convert one VITA 49 packet
    auto process_packet = [&](const uint8_t* data, size_t len, const struct sockaddr_in& src) {
        // Of DIFI only signal data and context; version, flow control and link
        // establishment packets are not converted
        const int difi_class = difi_packet_class(data, len);
        if (difi_class > DIFI_SAMPLE_COUNT_CONTEXT) {
            n_other++;
            return;
        }

        const size_t words = len / 4;
        memcpy(in_buf, data, len);
        if (difi_class >= 0)
            difi_clear_scaling_level((uint8_t*)in_buf, len);
        memcpy(work, in_buf, len);
        const unsigned pad_bits = vita49_pad_bit_count((const uint8_t*)work, len);
        vita49_clear_pad_bit_count((uint8_t*)work, len);

        struct vrt_packet in;
        int32_t           rv = vrt_read_packet(work, (int32_t)words, &in, true);
        if (rv < 0) {
            n_invalid++;
            if (n_invalid <= 10)
                fprintf(stderr, "# Invalid VITA 49.0 packet: %s\n", vrt_string_error(rv));
            if (continue_on_bad_packet) {
                memcpy(work, in_buf, len);
                vita49_clear_pad_bit_count((uint8_t*)work, len);
                rv = vrt_read_packet(work, (int32_t)words, &in, false);
            }
        }

        if (rv >= 0) {
            if (difi_class >= 0 and in.header.packet_type == VRT_PT_IF_CONTEXT and
                in.if_context.has.timestamp_adjustment)
                in.if_context.timestamp_adjustment = difi_fs_to_ps(in.if_context.timestamp_adjustment);
            const uint32_t sid = vrt_has_stream_id(&in.header) ? in.fields.stream_id : 0;
            if (not have_stream and (is_data_type(in.header.packet_type) or
                                     in.header.packet_type == VRT_PT_IF_CONTEXT)) {
                stream_id   = sid;
                have_stream = true;
                std::cout << boost::format("# Converting incoming Stream ID 0x%08x from %s") % stream_id %
                                 inet_ntoa(src.sin_addr)
                          << std::endl;
            }

            if (have_stream and sid == stream_id and difi_class >= 0 and not reported_difi) {
                std::cout << boost::format("# DIFI stream, Information Class 0x%04x") %
                                 in.fields.class_id.information_class_code
                          << std::endl;
                reported_difi = true;
            }

            if (have_stream and sid == stream_id and in.header.packet_type == VRT_PT_IF_CONTEXT) {
                n_in_ctx++;
                const struct vrt_if_context& c = in.if_context;
                if (have_ctx and (c.context_field_change_indicator or
                                  not same_context_fields(c.has, in_ctx.has) or
                                  c.sample_rate != in_ctx.sample_rate or c.bandwidth != in_ctx.bandwidth or
                                  c.rf_reference_frequency != in_ctx.rf_reference_frequency or
                                  c.gain.stage1 != in_ctx.gain.stage1 or c.gain.stage2 != in_ctx.gain.stage2 or
                                  c.reference_level != in_ctx.reference_level))
                    ctx_dirty = true;

                // Fields not present keep their last value
                struct vrt_if_context merged = have_ctx ? in_ctx : c;
                if (have_ctx) {
#define TAKE(f)                \
if (c.has.f) {             \
    merged.has.f = true;   \
    merged.f     = c.f;    \
}
                    TAKE(reference_point_identifier) TAKE(bandwidth) TAKE(if_reference_frequency)
                    TAKE(rf_reference_frequency) TAKE(if_band_offset)
                    TAKE(reference_level) TAKE(gain) TAKE(sample_rate) TAKE(timestamp_adjustment)
                    TAKE(timestamp_calibration_time) TAKE(temperature) TAKE(state_and_event_indicators)
                    TAKE(data_packet_payload_format)
#undef TAKE
                }
                // Except the RF frequency offset, which holds only while it is sent:
                // a stale measurement would be worse than none
                merged.has.rf_reference_frequency_offset = c.has.rf_reference_frequency_offset;
                merged.rf_reference_frequency_offset     = c.rf_reference_frequency_offset;
                if (c.has.state_and_event_indicators) {
                    const struct vrt_state_and_event& se = c.state_and_event_indicators;
                    over_range  = over_range or (se.has.over_range and se.over_range);
                    sample_loss = sample_loss or (se.has.sample_loss and se.sample_loss);
                }
                // A new sample rate invalidates the sample-counted time line
                if (have_ctx and merged.sample_rate != in_ctx.sample_rate) {
                    restart_output();
                    have_anchor = false;
                    if (in_ctx.sample_rate > 0)
                        anchor_time = vrt_time_add_samples(anchor_time, since_anchor, in_ctx.sample_rate);
                    since_anchor = 0;
                }
                in_ctx   = merged;
                have_ctx = true;
                in_tsi   = in.header.tsi;

                if (in_ctx.has.data_packet_payload_format) {
                    const struct vrt_data_packet_payload_format& f = in_ctx.data_packet_payload_format;
                    struct vita49_layout l = {f.packing_method == VRT_PM_LINK_EFFICIENT,
                                              (unsigned)f.item_packing_field_size + 1u,
                                              (unsigned)f.data_item_size + 1u};
                    const char* problem = vita49_layout_problem(l);
                    if (not problem and f.real_or_complex != VRT_ROC_COMPLEX_CARTESIAN)
                        problem = "only complex Cartesian samples are supported";
                    if (not problem and f.data_item_format != VRT_DIF_SIGNED_FIXED_POINT)
                        problem = "only signed fixed-point samples are supported";
                    if (not problem and f.sample_component_repeat)
                        problem = "sample-component repeating is not supported";
                    if (not problem and f.vector_size != 0)
                        problem = "vectors of more than one sample are not supported";
                    if (problem) {
                        if (not warned_format)
                            std::cerr << "# Unsupported payload format: " << problem << std::endl;
                        warned_format = true;
                        have_layout   = false;
                    } else {
                        if (not have_layout or l.link_efficient != layout.link_efficient or
                            l.field_bits != layout.field_bits or l.item_bits != layout.item_bits) {
                            std::cout << boost::format("# Payload: %u-bit items in %u-bit fields, %s packing, "
                                                       "sample rate %.3f Hz") %
                                             l.item_bits % l.field_bits %
                                             (l.link_efficient ? "link-efficient" : "processing-efficient") %
                                             in_ctx.sample_rate
                                      << std::endl;
                            // A format change starts a new output packet
                            if (have_layout)
                                restart_output();
                        }
                        layout        = l;
                        have_layout   = true;
                        warned_format = false;
                    }
                }
                if (ctx_dirty) {
                    struct vrt_time_ps t;
                    if (not packet_time(in, in_ctx.has.sample_rate ? in_ctx.sample_rate : 0, &t))
                        t = have_anchor ? vrt_time_add_samples(anchor_time, since_anchor, in_ctx.sample_rate)
                                        : vrt_time_now();
                    send_context(t);
                }

            } else if (have_stream and sid == stream_id and is_data_type(in.header.packet_type)) {
                n_in_data++;
                const double rate = have_ctx and in_ctx.has.sample_rate ? in_ctx.sample_rate : 0;
                if (not have_layout or rate <= 0) {
                    n_no_ctx++;
                    if (have_ctx and rate <= 0 and not warned_rate) {
                        std::cerr << "# Context packets carry no sample rate; cannot timestamp." << std::endl;
                        warned_rate = true;
                    }
                } else {
                    // Packets lost, from the packet count
                    const int lost = expect_count < 0 ? 0 : (in.header.packet_count - expect_count + 16) % 16;

                    struct vrt_time_ps t_in;
                    in_tsi = in.header.tsi;
                    const bool has_time = packet_time(in, rate, &t_in);
                    if (not has_time) {
                        if (not warned_tsf and not ignore_timestamps)
                            std::cerr << "# Data packets have no absolute timestamp; "
                                         "using the host clock instead." << std::endl;
                        warned_tsf = true;
                        // Arrival times jitter, so the host clock sets only the start and
                        // the time after a loss, and never goes back over samples already sent
                        t_in = vrt_time_now();
                        const struct vrt_time_ps counted = vrt_time_add_samples(anchor_time, since_anchor, rate);
                        if (vrt_time_before(t_in, counted))
                            t_in = counted;
                    }

                    const size_t n_items =
                        vita49_unpack_items(in.body, (size_t)in.words_body, pad_bits, layout, items.data(),
                                            items.size());
                    const size_t n_samps = n_items / 2;

                    // Count samples from the last anchor rather than copying each
                    // packet's timestamp, so latch jitter and a coarse clock in the
                    // source do not reach the output. A jump of more than half a
                    // sample and the tolerance is a discontinuity and sets a new anchor.
                    const int64_t tolerance = (int64_t)std::max(0.5e12 / rate, tolerance_us * 1e6);
                    const int64_t d = have_anchor and has_time
                        ? vrt_time_diff_ps(t_in, vrt_time_add_samples(anchor_time, since_anchor, rate)) : 0;
                    const bool jump = std::llabs(d) > tolerance;

                    // A packet that arrives late, or twice: its place has been filled already
                    const bool late = zero_fill and lost >= 8 and d < -tolerance and d > -MAX_FILL_PS;
                    if (late) {
                        n_late++;
                    } else {
                        n_lost += (uint64_t)lost;
                        if (lost == 0 and jump)
                            n_discont++;
                        expect_count = (in.header.packet_count + 1) % 16;

                        if (have_anchor and (lost > 0 or jump)) {
                            uint64_t fill = 0;
                            bool     exact = not has_time; // the sample count still gives the time
                            if (zero_fill and not has_time) {
                                fill = (uint64_t)lost * last_samps;
                            } else if (zero_fill and d > 0 and d < MAX_FILL_PS) {
                                // Whole packets if the time agrees, since the timestamps can be
                                // coarse. The packet count does not show multiples of 16.
                                fill = (uint64_t)std::llround(d * 1e-12 * rate);
                                if (last_samps > 0) {
                                    const int64_t wraps =
                                        std::llround(((double)fill / (double)last_samps - lost) / 16);
                                    const int64_t whole = (lost + 16 * wraps) * (int64_t)last_samps;
                                    if (whole > 0 and std::abs((double)d - 1e12 * (double)whole / rate) <=
                                                          (double)tolerance) {
                                        fill  = (uint64_t)whole;
                                        exact = true;
                                    }
                                }
                            }
                            if (fill > 0) {
                                output_samples(nullptr, fill, rate);
                                n_filled += fill;
                                n_fills++;
                                sample_loss = true;
                                have_anchor = exact;
                            } else {
                                restart_output();
                                have_anchor = false;
                            }
                        } else if (have_anchor) {
                            max_deviation = std::max(max_deviation, (int64_t)std::llabs(d));
                        }
                        if (not have_anchor) {
                            anchor_time  = t_in;
                            since_anchor = 0;
                            have_anchor  = true;
                        }

                        output_samples(items.data(), n_samps, rate);
                        last_samps = n_samps;
                        n_samples += n_samps;
                    }
                }
            } else {
                n_other++;
            }
        }
    };

    // Packet protection, for each sender
    std::map<std::pair<uint32_t, uint16_t>, packet_protection> protection;
    uint64_t                                                   n_protected = 0;

    while (not stop_signal_called) {
        static uint32_t    recv_buf[16384];
        const uint8_t*     data = (const uint8_t*)recv_buf;
        struct sockaddr_in src;
        socklen_t          sl  = sizeof src;
        ssize_t            len = recvfrom(sock, recv_buf, sizeof recv_buf, 0, (struct sockaddr*)&src, &sl);
        const auto         now = std::chrono::steady_clock::now();

        if (len > 0 and (not vm.count("source") or src.sin_addr.s_addr == source_addr.s_addr) and len % 4 == 0) {
            const std::pair<uint32_t, uint16_t> sender = {src.sin_addr.s_addr, src.sin_port};

            auto it = protection.find(sender);
            if (packet_protection_detect(data, (size_t)len)) {
                if (it == protection.end()) {
                    it = protection.emplace(sender, [&, src](const uint8_t* d, size_t n) { process_packet(d, n, src); })
                             .first;
                    std::cout << boost::format("# Packet protection from %s: %u x %u data packets per block") %
                                     inet_ntoa(src.sin_addr) % (unsigned)data[8] % (unsigned)data[9]
                              << std::endl;
                }
                n_protected++;
                it->second.protected_packet(data, (size_t)len);
            } else if (it != protection.end()) {
                it->second.other_packet(data, (size_t)len);
            } else {
                process_packet(data, (size_t)len, src);
            }
        }

        // Periodic context, as the other vrt-iq-tools sources send it
        if (have_ctx and in_ctx.has.sample_rate and
            now - last_context > std::chrono::milliseconds(VRT_CONTEXT_INTERVAL)) {
            last_context = now;
            send_context(have_anchor ? vrt_time_add_samples(anchor_time, since_anchor, in_ctx.sample_rate) : vrt_time_now());
        }
    }

    for (auto& sender : protection)
        sender.second.flush();

    if (stats) {
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
        std::cout << std::endl
                  << boost::format("# Received %llu data and %llu context packets in %.1f s (%llu other, "
                                   "%llu invalid)\n") %
                         n_in_data % n_in_ctx % secs % n_other % n_invalid
                  << boost::format("# Lost %llu packets, %llu timestamp discontinuities, %llu data packets "
                                   "before a usable context\n") %
                         n_lost % n_discont % n_no_ctx
                  << boost::format("# Largest timestamp deviation within the tolerance: %.3f us\n") %
                         (max_deviation / 1e6)
                  << boost::format("# Sent %llu packets of %u samples (%llu samples converted, %llu dropped at "
                                   "gaps)") %
                         n_out % VRT_SAMPLES_PER_PACKET % n_samples % n_dropped_samples
                  << std::endl;
        if (n_protected) {
            uint64_t n_repaired = 0, n_missing = 0, n_unused = 0, n_unknown = 0;
            for (const auto& sender : protection) {
                n_repaired += sender.second.n_repaired;
                n_missing += sender.second.n_missing;
                n_unused += sender.second.n_unused;
                n_unknown += sender.second.n_unknown;
            }
            std::cout << boost::format("# Packet protection: %llu packets received, %llu lost packets repaired, "
                                       "%llu not repaired, %llu late or double, %llu of an unknown kind") %
                             n_protected % n_repaired % n_missing % n_unused % n_unknown
                      << std::endl;
        }
        if (zero_fill)
            std::cout << boost::format("# Filled %llu gaps with %llu zero samples, %llu late packets ignored") %
                             n_fills % n_filled % n_late
                      << std::endl;
    }

    close(sock);
    zmq_close(zmq_out);
    zmq_ctx_destroy(zmq_ctx);
    return EXIT_SUCCESS;
}
