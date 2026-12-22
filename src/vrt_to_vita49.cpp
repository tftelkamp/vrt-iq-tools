//
// Copyright 2026 by Thomas Telkamp
//
// SPDX-License-Identifier: MIT
//
// Send a vrt-iq-tools stream as a standard VITA 49.0 stream over UDP: 16-bit
// ci16_le samples are reduced to 1 to 16 bits per component, packed
// big-endian, and split into packets that fit the network MTU. The reverse of
// vita49_to_vrt. With --profile difi the stream is a DIFI 1.3 (IEEE-ISTO Std
// 4900) Basic Data Plane stream.

#include <boost/format.hpp>
#include <boost/program_options.hpp>

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstring>
#include <iostream>
#include <thread>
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

// Packets are spread slightly faster than real time, to catch up after a delay
// and when the clock of the source runs faster than ours
#define PACE_SPEED 1.05

// IPv4 + UDP header bytes, subtracted from the MTU
#define IP_UDP_OVERHEAD 28

#define MAX_OUT_WORDS 65535

static uint32_t parse_u32(const std::string& text, const char* name) {
    try {
        size_t        used = 0;
        unsigned long v    = std::stoul(text, &used, 0);
        if (used == text.size() and v <= 0xFFFFFFFFUL)
            return (uint32_t)v;
    } catch (...) {
    }
    std::cerr << "Invalid value for --" << name << ": " << text << std::endl;
    exit(EXIT_FAILURE);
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
    std::string zmq_address, udp_address, interface_address, packing, rounding, tsi_name, tsm_name, profile;
    std::string stream_id_s, oui_s, info_class_s, packet_class_s, ctx_info_class_s, ctx_packet_class_s;
    uint16_t    port, instance, udp_port;
    uint32_t    channel, bits, mtu, samples_per_packet = 0, context_interval;
    int         hwm, ttl, leap_seconds;
    double      gain_db, bandwidth_override = 0, rf_freq_override = 0, reference_level_override = 0;
    uint32_t    reference_point = 0;

    po::options_description desc("Allowed options");
    // clang-format off
    desc.add_options()
        ("help", "help message")
        ("profile", po::value<std::string>(&profile)->default_value("default"),
            "preset for the options below: 'default', 'spectralnet' to match the RT Logic SpectralNet "
            "appliance (OUI 0x7C386C, a packet counter in place of the class codes of data packets, 12 bits, "
            "448 samples or 444 with --packet-protection, Stream ID 0, context "
            "every 100 ms), or 'difi' for a DIFI 1.3 Basic Data Plane stream (OUI 0x6A621E, Information "
            "Class 0x0000, 4 to 16 bits, and the DIFI context fields). "
            "Options given explicitly override the profile")
        // Samples
        ("bits", po::value<uint32_t>(&bits)->default_value(16), "output bits per I or Q component (1 to 16)")
        ("packing", po::value<std::string>(&packing)->default_value("link"), "packing method: link or processing (efficient)")
        ("gain", po::value<double>(&gain_db)->default_value(0), "digital gain in dB before reducing the bits; the Reference Level is lowered to match")
        ("rounding", po::value<std::string>(&rounding)->default_value("round"), "how low bits are dropped: round or truncate")
        // Packets
        ("mtu", po::value<uint32_t>(&mtu)->default_value(1500), "largest IP packet in bytes; sets the samples per packet")
        ("samples-per-packet", po::value<uint32_t>(&samples_per_packet), "complex samples per packet (overrides --mtu)")
        ("pad-bit-count", "report payload padding in the Class ID (otherwise a sample count without padding is chosen)")
        ("trailer", "add a trailer (valid data, reference lock, calibrated time, over-range, sample loss)")
        ("packet-protection", "protect the data packets as an RT Logic SpectralNet does: two parity packets after every 40, so a receiver can repair one or two lost packets in a row. Sets the top bit of the Stream ID, which a SpectralNet needs")
        ("pace", "spread packets evenly in time (default)")
        ("no-pace", "send the packets of each input packet as a burst, without spreading them in time")
        // Context
        ("bandwidth", po::value<double>(&bandwidth_override), "bandwidth in Hz to report (default: the input's, but no more than the sample rate)")
        ("rf-freq", po::value<double>(&rf_freq_override), "RF reference frequency in Hz to report instead of the input's")
        ("reference-level", po::value<double>(&reference_level_override), "Reference Level in dBm to report: the input power of a full-scale sine wave in the outgoing samples")
        ("reference-point", po::value<uint32_t>(&reference_point), "Reference Point Identifier to report (DIFI: 75 RF, 100 IF, 25 antenna feed, 15 air interface; its default is 75)")
        // Time
        ("tsi", po::value<std::string>(&tsi_name)->default_value("other"), "integer timestamp type: other, utc or gps")
        ("gps-leap-seconds", po::value<int>(&leap_seconds)->default_value(18), "GPS-UTC offset for --tsi gps")
        ("context-tsm", po::value<std::string>(&tsm_name)->default_value("coarse"), "context timestamp mode: coarse or fine")
        ("context-interval", po::value<uint32_t>(&context_interval)->default_value(VRT_CONTEXT_INTERVAL), "context packet interval in ms (also sent on any change)")
        // Identity
        ("stream-id", po::value<std::string>(&stream_id_s), "outgoing Stream ID (default 1<<channel)")
        ("oui", po::value<std::string>(&oui_s)->default_value("0xFF5454"), "Class ID OUI")
        ("info-class", po::value<std::string>(&info_class_s)->default_value("0"), "Information Class Code of data packets")
        ("packet-class", po::value<std::string>(&packet_class_s)->default_value("0"), "Packet Class Code of data packets")
        ("context-info-class", po::value<std::string>(&ctx_info_class_s), "Information Class Code of context packets (default: as data)")
        ("context-packet-class", po::value<std::string>(&ctx_packet_class_s), "Packet Class Code of context packets (default: as data)")
        ("no-class-id", "leave the Class ID out")
        // Input
        ("channel", po::value<uint32_t>(&channel)->default_value(0), "VRT channel")
        ("address", po::value<std::string>(&zmq_address)->default_value("localhost"), "VRT ZMQ address")
        ("instance", po::value<uint16_t>(&instance)->default_value(0), "VRT ZMQ instance")
        ("port", po::value<uint16_t>(&port), "VRT ZMQ port")
        ("hwm", po::value<int>(&hwm)->default_value(10000), "VRT ZMQ HWM")
        // Output
        ("udp-address", po::value<std::string>(&udp_address)->default_value("127.0.0.1"), "destination address (unicast or multicast)")
        ("udp-port", po::value<uint16_t>(&udp_port)->default_value(50000), "destination UDP port")
        ("ttl", po::value<int>(&ttl), "IP TTL, 1 to 255 (default: 1 for multicast, the system default for unicast)")
        ("interface", po::value<std::string>(&interface_address), "local address of the interface to send multicast on")
        ("progress", "periodically display rates and clipping")
        ("stats", "show statistics on exit")
    ;
    // clang-format on
    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << boost::format("VRT to VITA 49 over UDP. %s") % desc << std::endl;
        std::cout << "This application sends one channel of a VRT stream as a standard VITA 49.0 stream\n"
                     "over UDP. The 16-bit samples are reduced to --bits per component (keeping the\n"
                     "most significant bits, so full scale stays full scale), packed big-endian, and\n"
                     "split into packets that fit the MTU. The reverse of vita49_to_vrt.\n"
                  << std::endl;
        return ~0;
    }

    // Profile: fills in options the user did not give
    const bool protect       = vm.count("packet-protection") > 0;
    bool       class_counter = false; // the class codes of data packets are a 32-bit packet counter
    if (profile == "spectralnet") {
        if (vm["bits"].defaulted())
            bits = 12;
        if (vm["packing"].defaulted())
            packing = "link";
        if (not vm.count("samples-per-packet"))
            samples_per_packet = protect ? 444 : 448;
        if (not vm.count("stream-id"))
            stream_id_s = "0";
        if (vm["oui"].defaulted())
            oui_s = "0x7C386C";
        class_counter = vm["info-class"].defaulted() and vm["packet-class"].defaulted();
        if (not vm.count("context-info-class"))
            ctx_info_class_s = "0";
        if (not vm.count("context-packet-class"))
            ctx_packet_class_s = "0";
        if (vm["tsi"].defaulted())
            tsi_name = "other";
        if (vm["context-tsm"].defaulted())
            tsm_name = "coarse";
        if (vm["context-interval"].defaulted())
            context_interval = 100;
    } else if (profile == "difi") {
        if (not vm.count("context-packet-class"))
            ctx_packet_class_s = "0x0001";
        if (vm["oui"].defaulted())
            oui_s = "0x6A621E";
    } else if (profile != "default") {
        std::cerr << "Unknown profile: " << profile << std::endl;
        return EXIT_FAILURE;
    }

    const bool progress      = vm.count("progress") > 0;
    const bool stats         = vm.count("stats") > 0;
    const bool report_pad    = vm.count("pad-bit-count") > 0;
    const bool with_trailer  = vm.count("trailer") > 0;
    const bool pace          = vm.count("no-pace") == 0;
    const bool with_class_id = vm.count("no-class-id") == 0;
    const bool set_bandwidth = vm.count("bandwidth") > 0;
    const bool set_rf_freq   = vm.count("rf-freq") > 0;
    const bool set_ref_level = vm.count("reference-level") > 0;
    const bool set_ref_point = vm.count("reference-point") > 0;
    const bool difi          = profile == "difi";
    if (set_bandwidth and bandwidth_override < 0) {
        std::cerr << "--bandwidth must not be negative." << std::endl;
        return EXIT_FAILURE;
    }

    if (channel >= 32) {
        std::cerr << "Channel must be below 32." << std::endl;
        return EXIT_FAILURE;
    }
    if (bits < 1 or bits > 16) {
        std::cerr << "--bits must be 1 to 16." << std::endl;
        return EXIT_FAILURE;
    }
    if (packing != "link" and packing != "processing") {
        std::cerr << "--packing must be link or processing." << std::endl;
        return EXIT_FAILURE;
    }
    if (rounding != "round" and rounding != "truncate") {
        std::cerr << "--rounding must be round or truncate." << std::endl;
        return EXIT_FAILURE;
    }
    if (difi) {
        // What the DIFI standard fixes cannot be overridden
        const char* problem = nullptr;
        if (bits < 4)
            problem = "--bits must be 4 to 16";
        else if (packing != "link")
            problem = "--packing must be link";
        else if (with_trailer)
            problem = "--trailer is not allowed";
        else if (report_pad)
            problem = "padding is not allowed, so neither is --pad-bit-count";
        else if (protect)
            problem = "--packet-protection is not allowed";
        else if (not with_class_id)
            problem = "the Class ID is mandatory";
        else if (context_interval > 0 and context_interval < DIFI_MIN_CONTEXT_INTERVAL_MS)
            problem = "--context-interval must be at least 50 ms";
        else if (set_ref_point and reference_point != DIFI_REFERENCE_POINT_AIR and
                 reference_point != DIFI_REFERENCE_POINT_FEED and reference_point != DIFI_REFERENCE_POINT_RF and
                 reference_point != DIFI_REFERENCE_POINT_IF)
            problem = "--reference-point must be 15, 25, 75 or 100";
        if (problem) {
            std::cerr << "DIFI: " << problem << "." << std::endl;
            return EXIT_FAILURE;
        }
    }
    enum vrt_tsi out_tsi;
    if (tsi_name == "other")
        out_tsi = VRT_TSI_OTHER;
    else if (tsi_name == "utc")
        out_tsi = VRT_TSI_UTC;
    else if (tsi_name == "gps")
        out_tsi = VRT_TSI_GPS;
    else {
        std::cerr << "--tsi must be other, utc or gps." << std::endl;
        return EXIT_FAILURE;
    }
    enum vrt_tsm ctx_tsm;
    if (tsm_name == "coarse")
        ctx_tsm = VRT_TSM_COARSE;
    else if (tsm_name == "fine")
        ctx_tsm = VRT_TSM_FINE;
    else {
        std::cerr << "--context-tsm must be coarse or fine." << std::endl;
        return EXIT_FAILURE;
    }

    const uint32_t out_stream_id    = (stream_id_s.empty() ? (1u << channel) : parse_u32(stream_id_s, "stream-id")) |
                                   (protect ? PACKET_PROTECTION_STREAM_ID : 0);
    const uint32_t oui              = parse_u32(oui_s, "oui");
    const uint32_t info_class       = parse_u32(info_class_s, "info-class");
    const uint32_t packet_class     = parse_u32(packet_class_s, "packet-class");
    const uint32_t ctx_info_class   = ctx_info_class_s.empty() ? info_class : parse_u32(ctx_info_class_s, "context-info-class");
    const uint32_t ctx_packet_class = ctx_packet_class_s.empty() ? packet_class : parse_u32(ctx_packet_class_s, "context-packet-class");
    if (oui > 0xFFFFFF or info_class > 0xFFFF or packet_class > 0xFFFF or ctx_info_class > 0xFFFF or
        ctx_packet_class > 0xFFFF) {
        std::cerr << "OUI is 24 bits and class codes are 16 bits." << std::endl;
        return EXIT_FAILURE;
    }

    const struct vita49_layout layout = {packing == "link", bits, bits};
    const bool                 round  = rounding == "round";
    const double               gain   = std::pow(10.0, gain_db / 20.0);

    // Samples per packet
    const uint32_t header_words  = 1 + 1 + (with_class_id ? 2 : 0) + 1 + 2 + (with_trailer ? 1 : 0);
    const uint32_t overhead      = IP_UDP_OVERHEAD + (protect ? PACKET_PROTECTION_HEADER_BYTES : 0);
    const int64_t  payload_words = ((int64_t)mtu - overhead) / 4 - header_words;
    unsigned       pad_bits      = 0;
    if (vm.count("samples-per-packet") or profile == "spectralnet") {
        if (samples_per_packet == 0) {
            std::cerr << "--samples-per-packet must be at least 1." << std::endl;
            return EXIT_FAILURE;
        }
        const size_t words = vita49_words_for(2 * (size_t)samples_per_packet, layout, &pad_bits);
        if (words + header_words > MAX_OUT_WORDS) {
            std::cerr << "--samples-per-packet is too large for a VITA 49 packet." << std::endl;
            return EXIT_FAILURE;
        }
        if ((int64_t)words > payload_words)
            std::cerr << "# Warning: packets of " << (words + header_words) * 4 + overhead
                      << " bytes exceed the MTU of " << mtu << " and will be fragmented." << std::endl;
    } else {
        if (payload_words < 1) {
            std::cerr << "--mtu is too small." << std::endl;
            return EXIT_FAILURE;
        }
        uint32_t n = layout.link_efficient ? (uint32_t)(payload_words * 32 / (2 * layout.field_bits))
                                           : (uint32_t)(payload_words * (32 / layout.field_bits) / 2);
        if (n == 0) {
            std::cerr << "--mtu is too small for one sample." << std::endl;
            return EXIT_FAILURE;
        }
        uint32_t best = n;
        if (not report_pad) {
            // Prefer a count that fills the last word like every other one, so
            // no Pad Bit Count is needed
            const unsigned ideal = layout.link_efficient ? 0 : 32 % layout.field_bits;
            for (uint32_t m = n; m > 0 and m + 32 > n; m--) {
                unsigned pb;
                vita49_words_for(2 * (size_t)m, layout, &pb);
                if (pb == ideal) {
                    best = m;
                    break;
                }
            }
        }
        samples_per_packet = best;
        vita49_words_for(2 * (size_t)samples_per_packet, layout, &pad_bits);
    }
    const uint32_t granularity = difi ? difi_sample_granularity(bits) : 1;
    if (samples_per_packet % granularity) {
        std::cerr << boost::format("DIFI: %u-bit samples need a multiple of %u samples per packet.") % bits %
                         granularity
                  << std::endl;
        return EXIT_FAILURE;
    }
    if (difi and (vita49_words_for(2 * (size_t)samples_per_packet, layout, nullptr) + header_words) * 4 +
                         IP_UDP_OVERHEAD > DIFI_MAX_IP_PACKET) {
        std::cerr << "DIFI: packets must not be larger than " << DIFI_MAX_IP_PACKET << " bytes." << std::endl;
        return EXIT_FAILURE;
    }
    if (pad_bits >= layout.field_bits and not (report_pad and with_class_id))
        std::cerr << "# Warning: " << pad_bits << " pad bits per packet and no Pad Bit Count; "
                  << "a receiver may decode extra samples. Use --pad-bit-count." << std::endl;
    if (report_pad and not with_class_id)
        std::cerr << "# Warning: --pad-bit-count needs a Class ID; padding is not reported." << std::endl;

    // ZMQ input
    context_type vrt_context;
    init_context(&vrt_context);
    packet_type vrt_packet = {};
    vrt_packet.channel_filt = 1u << channel;
    vrt_packet.first_frame  = true;

    const uint16_t main_port = vm.count("port") ? port : DEFAULT_MAIN_PORT + MAX_CHANNELS * instance;
    void*          zmq_ctx   = zmq_ctx_new();
    void*          sub       = zmq_socket(zmq_ctx, ZMQ_SUB);
    zmq_setsockopt(sub, ZMQ_RCVHWM, &hwm, sizeof hwm);
    int rcvtimeo = 200;
    zmq_setsockopt(sub, ZMQ_RCVTIMEO, &rcvtimeo, sizeof rcvtimeo);
    std::string connect_string = "tcp://" + zmq_address + ":" + std::to_string(main_port);
    if (zmq_connect(sub, connect_string.c_str()) != 0) {
        std::cerr << "ZMQ connect to " << connect_string << " failed: " << zmq_strerror(zmq_errno()) << std::endl;
        return EXIT_FAILURE;
    }
    zmq_setsockopt(sub, ZMQ_SUBSCRIBE, "", 0);

    // UDP output
    int sock = socket(AF_INET, SOCK_DGRAM, 0);
    if (sock < 0) {
        perror("socket");
        return EXIT_FAILURE;
    }
    struct sockaddr_in dest = {};
    dest.sin_family         = AF_INET;
    dest.sin_port           = htons(udp_port);
    if (inet_pton(AF_INET, udp_address.c_str(), &dest.sin_addr) != 1) {
        std::cerr << "Invalid UDP address: " << udp_address << std::endl;
        return EXIT_FAILURE;
    }
    if (vm.count("ttl") && (ttl < 1 || ttl > 255)) {
        std::cerr << "--ttl must be 1 to 255." << std::endl;
        return EXIT_FAILURE;
    }
    if (IN_MULTICAST(ntohl(dest.sin_addr.s_addr))) {
        // Multicast stays on the local network unless asked otherwise
        unsigned char mttl = vm.count("ttl") ? (unsigned char)ttl : 1;
        if (setsockopt(sock, IPPROTO_IP, IP_MULTICAST_TTL, &mttl, sizeof mttl) < 0) {
            perror("IP_MULTICAST_TTL");
            return EXIT_FAILURE;
        }
        if (vm.count("interface")) {
            struct in_addr ifaddr;
            if (inet_pton(AF_INET, interface_address.c_str(), &ifaddr) != 1) {
                std::cerr << "Invalid interface address: " << interface_address << std::endl;
                return EXIT_FAILURE;
            }
            setsockopt(sock, IPPROTO_IP, IP_MULTICAST_IF, &ifaddr, sizeof ifaddr);
        }
    } else if (vm.count("ttl")) {
        if (setsockopt(sock, IPPROTO_IP, IP_TTL, &ttl, sizeof ttl) < 0) {
            perror("IP_TTL");
            return EXIT_FAILURE;
        }
    }
    int sndbuf = 8 << 20;
    setsockopt(sock, SOL_SOCKET, SO_SNDBUF, &sndbuf, sizeof sndbuf);

    std::signal(SIGINT, &sig_int_handler);
    std::cout << boost::format("Reading VRT channel %u from %s, sending %s to %s:%u: %u-bit %s-efficient, "
                               "%u samples per packet (%u pad bits), Stream ID 0x%08x. Press Ctrl + C to stop.") %
                     channel % connect_string % (difi ? "DIFI" : "VITA 49.0") % udp_address % udp_port % bits % packing % samples_per_packet %
                     pad_bits % out_stream_id
              << std::endl;

    // State
    static uint32_t       zbuf[ZMQ_BUFFER_SIZE];
    static uint32_t       ctxbuf[ZMQ_BUFFER_SIZE];
    static uint32_t       outbuf[MAX_OUT_WORDS];
    uint32_t              last_difi_ctx[DIFI_CONTEXT_WORDS] = {};
    std::vector<uint32_t> payload(MAX_OUT_WORDS);
    std::vector<int32_t>  fifo;    // reduced I/Q items waiting to be sent
    std::vector<uint8_t>  fifo_clip; // per sample: a component clipped
    fifo.reserve(2 * (VRT_SAMPLES_PER_PACKET + samples_per_packet));

    struct vrt_if_context in_ctx = {};
    bool                  have_ctx = false, input_ok = true, warned_input = false, warned_bandwidth = false;
    bool                  warned_hz = false, warned_level = false;
    bool                  ctx_pending = false; // DIFI: a context to send with the next data packet
    // Events reported by the source since the last outgoing context packet
    bool                  over_range = false, sample_loss = false;
    struct vrt_if_context last_sent = {};
    bool                  have_sent_ctx = false;
    struct vrt_time_ps    last_in_ctx_time = {};

    bool               have_anchor  = false;
    struct vrt_time_ps anchor_time  = {};
    uint64_t           sent_samples = 0; // samples sent since the anchor
    bool               loss_pending = false;
    uint8_t            data_count = 0, ctx_count = 0;
    uint32_t           data_total = 0; // data packets sent, modulo 2^32

    uint64_t n_in = 0, n_lost = 0, n_discont = 0, n_out = 0, n_ctx = 0, n_samples = 0, n_clipped = 0,
             n_send_err = 0, n_bytes = 0, n_cut = 0;

    auto start_time   = std::chrono::steady_clock::now();
    auto last_context = start_time;
    auto last_update  = start_time;
    auto next_send    = start_time;
    bool waited       = true; // there was no input waiting since the last data packet
    uint64_t upd_samples = 0, upd_clipped = 0, upd_bytes = 0, upd_packets = 0;

    // Integer-seconds timestamp in the requested TSI
    auto out_seconds = [&](const struct vrt_time_ps& t) -> uint32_t {
        if (out_tsi == VRT_TSI_GPS)
            return (uint32_t)(t.seconds - GPS_UNIX_OFFSET + leap_seconds);
        return (uint32_t)t.seconds;
    };

    auto send_buffer = [&](const void* buf, size_t bytes) {
        if (sendto(sock, buf, bytes, 0, (struct sockaddr*)&dest, sizeof dest) < 0) {
            if (n_send_err++ < 10)
                perror("sendto");
        } else {
            n_bytes += bytes;
            upd_bytes += bytes;
        }
    };
    packet_protection_encoder protection(send_buffer);

    auto send_context = [&](const struct vrt_time_ps& t) {
        struct vrt_packet pc;
        vrt_init_packet(&pc);
        pc.header.packet_type                  = VRT_PT_IF_CONTEXT;
        pc.header.tsm                          = ctx_tsm;
        pc.header.tsi                          = out_tsi;
        pc.header.tsf                          = VRT_TSF_REAL_TIME;
        pc.header.packet_count                 = ctx_count;
        pc.fields.stream_id                    = out_stream_id;
        pc.header.has.class_id                 = with_class_id;
        pc.fields.class_id.oui                 = oui;
        pc.fields.class_id.information_class_code = (uint16_t)ctx_info_class;
        pc.fields.class_id.packet_class_code   = (uint16_t)ctx_packet_class;
        pc.fields.integer_seconds_timestamp    = out_seconds(t);
        pc.fields.fractional_seconds_timestamp = t.frac_ps;

        struct vrt_if_context c = in_ctx;
        // Fields that point into the input buffer are not carried over
        c.has.gps_ascii                 = false;
        c.has.context_association_lists = false;
        c.has.data_packet_payload_format = true;
        c.state_and_event_indicators.over_range  = c.state_and_event_indicators.has.over_range and over_range;
        c.state_and_event_indicators.sample_loss = c.state_and_event_indicators.has.sample_loss and sample_loss;

        // Bandwidth is the usable spectrum of the stream (VITA 49.0 Rule
        // 7.1.5.4-1), which a complex stream cannot have more of than its
        // sample rate. Sources report their analog filter here, which can be
        // far wider, and receivers then reject the stream.
        if (set_bandwidth) {
            c.has.bandwidth = true;
            c.bandwidth     = bandwidth_override;
        } else if (c.has.bandwidth and c.has.sample_rate and c.bandwidth > c.sample_rate) {
            if (not warned_bandwidth)
                std::cerr << boost::format("# Input reports %.0f Hz bandwidth at %.0f samples/s; sending %.0f Hz "
                                           "(use --bandwidth to choose another value).") %
                                 c.bandwidth % c.sample_rate % c.sample_rate
                          << std::endl;
            warned_bandwidth = true;
            c.bandwidth      = c.sample_rate;
        }
        if (set_rf_freq) {
            c.has.rf_reference_frequency = true;
            c.rf_reference_frequency     = rf_freq_override;
        }
        // The calibration time is in the same time scale as the timestamps
        if (out_tsi == VRT_TSI_GPS and c.has.timestamp_calibration_time and c.timestamp_calibration_time != 0)
            c.timestamp_calibration_time = out_seconds({(int64_t)c.timestamp_calibration_time, 0});
        if (set_ref_point) {
            c.has.reference_point_identifier = true;
            c.reference_point_identifier     = reference_point;
        }
        struct vrt_data_packet_payload_format& f = c.data_packet_payload_format;
        f.packing_method          = layout.link_efficient ? VRT_PM_LINK_EFFICIENT : VRT_PM_PROCESSING_EFFICIENT;
        f.real_or_complex         = VRT_ROC_COMPLEX_CARTESIAN;
        f.data_item_format        = VRT_DIF_SIGNED_FIXED_POINT;
        f.sample_component_repeat = false;
        f.event_tag_size          = 0;
        f.channel_tag_size        = 0;
        f.item_packing_field_size = (uint8_t)(layout.field_bits - 1);
        f.data_item_size          = (uint8_t)(layout.item_bits - 1);
        f.repeat_count            = 0;
        f.vector_size             = 0;
        // Digital gain: a weaker input now reaches full scale
        if (c.has.reference_level)
            c.reference_level -= (float)gain_db;
        if (set_ref_level) {
            c.has.reference_level = true;
            c.reference_level     = (float)reference_level_override;
        }
        if (c.has.gain and gain_db != 0) {
            if (c.gain.stage1 != 0)
                c.gain.stage2 += (float)gain_db;
            else
                c.gain.stage1 += (float)gain_db; // libvrt: stage 2 alone is not allowed
        }

        if (difi) {
            if (not c.has.reference_level and not warned_level) {
                std::cerr << "# The input has no Reference Level, which DIFI requires; sending 0 dBm "
                             "(use --reference-level to set it)." << std::endl;
                warned_level = true;
            }
            const double rate = c.sample_rate, freq = c.rf_reference_frequency;
            difi_set_context_fields(&c);
            if (not warned_hz and (c.sample_rate != rate or c.rf_reference_frequency != freq)) {
                std::cerr << boost::format("# DIFI has whole Hz only: sending sample rate %.0f for %.6f and RF "
                                           "frequency %.0f for %.6f.") %
                                 c.sample_rate % rate % c.rf_reference_frequency % freq
                          << std::endl;
                warned_hz = true;
            }
        }

        const bool changed = have_sent_ctx and
                             (not same_context_fields(c.has, last_sent.has) or c.sample_rate != last_sent.sample_rate or
                              c.bandwidth != last_sent.bandwidth or
                              c.rf_reference_frequency != last_sent.rf_reference_frequency or
                              c.if_reference_frequency != last_sent.if_reference_frequency or
                              c.gain.stage1 != last_sent.gain.stage1 or c.gain.stage2 != last_sent.gain.stage2 or
                              c.reference_level != last_sent.reference_level);
        c.context_field_change_indicator = changed or in_ctx.context_field_change_indicator;
        pc.if_context                    = c;

        int32_t rv = vrt_write_packet(&pc, ctxbuf, ZMQ_BUFFER_SIZE, true);
        if (rv < 0) {
            fprintf(stderr, "Failed to write context packet: %s\n", vrt_string_error(rv));
            return;
        }
        if (difi) {
            // The change indicator compares with the last packet sent, over all fields
            const bool differs = not have_sent_ctx or
                                 memcmp(ctxbuf + DIFI_CONTEXT_FIELDS_WORD, last_difi_ctx + DIFI_CONTEXT_FIELDS_WORD,
                                        (DIFI_CONTEXT_WORDS - DIFI_CONTEXT_FIELDS_WORD) * 4) != 0;
            uint8_t* cif = (uint8_t*)&ctxbuf[DIFI_CONTEXT_FIELDS_WORD - 1];
            cif[0]       = (uint8_t)((cif[0] & 0x7F) | (differs ? 0x80 : 0));
            memcpy(last_difi_ctx, ctxbuf, sizeof last_difi_ctx);
        }
        send_buffer(ctxbuf, (size_t)rv * 4);
        ctx_count = (ctx_count + 1) % 16;
        last_sent     = c;
        have_sent_ctx = true;
        over_range    = false;
        sample_loss   = false;
        n_ctx++;
    };

    // Send the first n samples of the fifo as one data packet
    auto send_data = [&](size_t n) {
        // DIFI: a new context has the timestamp of the first data packet it applies to
        if (ctx_pending) {
            ctx_pending  = false;
            last_context = std::chrono::steady_clock::now();
            send_context(vrt_time_add_samples(anchor_time, sent_samples, in_ctx.sample_rate));
        }

        unsigned pb    = 0;
        size_t   words = vita49_pack_items(fifo.data(), 2 * n, layout, payload.data(), payload.size(), &pb);

        struct vrt_packet p;
        vrt_init_packet(&p);
        p.header.packet_type                  = VRT_PT_IF_DATA_WITH_STREAM_ID;
        p.header.tsm                          = VRT_TSM_FINE;
        p.header.tsi                          = out_tsi;
        p.header.tsf                          = VRT_TSF_REAL_TIME;
        p.header.packet_count                 = data_count;
        p.fields.stream_id                    = out_stream_id;
        p.header.has.class_id                 = with_class_id;
        p.fields.class_id.oui                 = oui;
        p.fields.class_id.information_class_code = (uint16_t)(class_counter ? data_total >> 16 : info_class);
        p.fields.class_id.packet_class_code   = (uint16_t)(class_counter ? data_total : packet_class);
        const struct vrt_time_ps t            = vrt_time_add_samples(anchor_time, sent_samples, in_ctx.sample_rate);
        p.fields.integer_seconds_timestamp    = out_seconds(t);
        p.fields.fractional_seconds_timestamp = t.frac_ps;
        p.body                                = payload.data();
        p.words_body                          = (int32_t)words;

        bool clipped = false;
        for (size_t i = 0; i < n; i++)
            clipped = clipped or fifo_clip[i];

        p.header.has.trailer = with_trailer;
        if (with_trailer) {
            const struct vrt_state_and_event& se = in_ctx.state_and_event_indicators;
            p.trailer.has.valid_data             = true;
            p.trailer.valid_data                 = true;
            p.trailer.has.over_range             = true;
            p.trailer.over_range                 = clipped;
            p.trailer.has.sample_loss            = true;
            p.trailer.sample_loss                = loss_pending;
            if (in_ctx.has.state_and_event_indicators and se.has.reference_lock) {
                p.trailer.has.reference_lock = true;
                p.trailer.reference_lock     = se.reference_lock;
            }
            if (in_ctx.has.state_and_event_indicators and se.has.calibrated_time) {
                p.trailer.has.calibrated_time = true;
                p.trailer.calibrated_time     = se.calibrated_time;
            }
        }

        int32_t rv = vrt_write_packet(&p, outbuf, MAX_OUT_WORDS, true);
        if (rv < 0) {
            fprintf(stderr, "Failed to write data packet: %s\n", vrt_string_error(rv));
        } else {
            if (report_pad and pb)
                vita49_set_pad_bit_count((uint8_t*)outbuf, (size_t)rv * 4, pb);
            if (pace) {
                if (next_send > std::chrono::steady_clock::now())
                    std::this_thread::sleep_until(next_send);
                next_send += std::chrono::nanoseconds((int64_t)(1e9 * (double)n / in_ctx.sample_rate / PACE_SPEED));
            }
            if (protect)
                protection.data_packet((const uint8_t*)outbuf, (size_t)rv * 4);
            else
                send_buffer(outbuf, (size_t)rv * 4);
            loss_pending = false;
        }
        data_count = (data_count + 1) % 16;
        data_total++;
        n_out++;
        upd_packets++;
        sent_samples += n;
        fifo.erase(fifo.begin(), fifo.begin() + 2 * (ptrdiff_t)n);
        fifo_clip.erase(fifo_clip.begin(), fifo_clip.begin() + (ptrdiff_t)n);
    };

    // Send what is left before a gap or a rate change as a short packet. DIFI
    // does not allow padding, so the last few samples may have to go.
    auto flush = [&]() {
        const size_t n = fifo.size() / 2;
        n_cut += n % granularity;
        if (n >= granularity)
            send_data(n - n % granularity);
        fifo.clear();
        fifo_clip.clear();
    };

    while (not stop_signal_called) {
        int len = zmq_recv(sub, zbuf, sizeof zbuf, ZMQ_DONTWAIT);
        if (len < 0 and errno == EAGAIN) {
            waited = true;
            len    = zmq_recv(sub, zbuf, sizeof zbuf, 0);
        }
        const auto now = std::chrono::steady_clock::now();

        if (len >= 4 and vrt_process(zbuf, (uint32_t)(len / 4), &vrt_context, &vrt_packet)) {
            if (vrt_packet.context) {
                // vrt_process keeps only some fields; read the full context
                memcpy(ctxbuf, zbuf, (size_t)len);
                struct vrt_packet in;
                if (vrt_read_packet(ctxbuf, len / 4, &in, true) >= 0) {
                    const struct vrt_if_context& c = in.if_context;
                    const bool rate_changed = have_ctx and c.sample_rate != in_ctx.sample_rate;
                    const bool fields_changed =
                        have_ctx and (not same_context_fields(c.has, in_ctx.has) or rate_changed or
                                      c.bandwidth != in_ctx.bandwidth or
                                      c.rf_reference_frequency != in_ctx.rf_reference_frequency or
                                      c.if_reference_frequency != in_ctx.if_reference_frequency or
                                      c.gain.stage1 != in_ctx.gain.stage1 or c.gain.stage2 != in_ctx.gain.stage2 or
                                      c.reference_level != in_ctx.reference_level);
                    // Samples still waiting belong to the old sample rate
                    if (rate_changed and have_anchor) {
                        flush();
                        have_anchor = false;
                    }
                    in_ctx           = c;
                    have_ctx         = true;
                    if (c.has.state_and_event_indicators) {
                        const struct vrt_state_and_event& se = c.state_and_event_indicators;
                        over_range  = over_range or (se.has.over_range and se.over_range);
                        sample_loss = sample_loss or (se.has.sample_loss and se.sample_loss);
                    }
                    last_in_ctx_time = {(int64_t)in.fields.integer_seconds_timestamp,
                                        in.fields.fractional_seconds_timestamp};
                    input_ok         = true;
                    if (in_ctx.has.data_packet_payload_format and
                        in_ctx.data_packet_payload_format.data_item_size + 1 != 16) {
                        input_ok = false;
                        if (not warned_input)
                            std::cerr << "# Input has " << in_ctx.data_packet_payload_format.data_item_size + 1
                                      << "-bit samples; only 16-bit VRT streams can be converted." << std::endl;
                        warned_input = true;
                    }
                    if (not in_ctx.has.sample_rate or in_ctx.sample_rate <= 0)
                        input_ok = false;
                    // Send straight away when something changed
                    if (not have_sent_ctx or in_ctx.context_field_change_indicator or fields_changed) {
                        if (difi) {
                            ctx_pending = true; // goes out with the next data packet
                        } else {
                            send_context(last_in_ctx_time);
                            last_context = now;
                        }
                    }
                }
            } else if (vrt_packet.data and have_ctx and input_ok) {
                n_in++;
                const double             rate = in_ctx.sample_rate;
                const struct vrt_time_ps t_in = {(int64_t)vrt_packet.integer_seconds_timestamp,
                                                 vrt_packet.fractional_seconds_timestamp};
                const size_t             nsamp = vrt_packet.num_rx_samps;
                if (vrt_packet.lost_frame)
                    n_lost++;

                if (have_anchor) {
                    const int64_t d = vrt_time_diff_ps(
                        t_in, vrt_time_add_samples(anchor_time, sent_samples + fifo.size() / 2, rate));
                    const bool jump = std::llabs(d) > (int64_t)(0.5e12 / rate);
                    if (jump)
                        n_discont++;
                    if (jump or vrt_packet.lost_frame) {
                        flush();
                        have_anchor  = false;
                        loss_pending = true;
                    }
                }
                if (not have_anchor) {
                    anchor_time  = t_in;
                    sent_samples = 0;
                    have_anchor  = true;
                }

                const uint8_t* src = (const uint8_t*)&zbuf[vrt_packet.offset];
                for (size_t i = 0; i < nsamp; i++) {
                    int16_t si, sq;
                    vita49_get_ci16_le(src + 4 * i, &si, &sq);
                    bool clipped = false;
                    fifo.push_back(vita49_reduce(si, bits, gain, round, &clipped));
                    fifo.push_back(vita49_reduce(sq, bits, gain, round, &clipped));
                    fifo_clip.push_back(clipped);
                    if (clipped) {
                        n_clipped++;
                        upd_clipped++;
                    }
                }
                n_samples += nsamp;
                upd_samples += nsamp;

                // Keep to the schedule while input is waiting, so a late packet is made up for.
                // When the input has run dry, start again from now, instead of sending a burst.
                if (waited)
                    next_send = std::max(next_send, std::chrono::steady_clock::now());
                waited = false;
                while (fifo.size() / 2 >= samples_per_packet)
                    send_data(samples_per_packet);
            }
        }

        if (have_sent_ctx and context_interval > 0 and
            now - last_context >= std::chrono::milliseconds(context_interval)) {
            last_context = now;
            send_context(have_anchor ? vrt_time_add_samples(anchor_time, sent_samples, in_ctx.sample_rate)
                                     : last_in_ctx_time);
        }

        if (progress and now - last_update >= std::chrono::seconds(1)) {
            const double dt = std::chrono::duration<double>(now - last_update).count();
            std::cout << boost::format("\t%.6f Msps in, %.0f packets/s, %.3f Mbit/s out, %.3f%% samples clipped") %
                             (upd_samples / dt / 1e6) % (upd_packets / dt) % (upd_bytes * 8 / dt / 1e6) %
                             (upd_samples ? 100.0 * upd_clipped / upd_samples : 0.0)
                      << std::endl;
            last_update = now;
            upd_samples = upd_clipped = upd_bytes = upd_packets = 0;
        }
    }

    if (stats) {
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
        std::cout << std::endl
                  << boost::format("# Received %llu VRT data packets (%llu samples) in %.1f s; %llu lost, %llu "
                                   "timestamp discontinuities\n") %
                         n_in % n_samples % secs % n_lost % n_discont
                  << boost::format("# Sent %llu data and %llu context packets, %llu bytes, %llu send errors; "
                                   "%llu samples clipped") %
                         n_out % n_ctx % n_bytes % n_send_err % n_clipped
                  << std::endl;
        if (protect)
            std::cout << boost::format("# Packet protection: %llu parity packets sent") % protection.n_parity
                      << std::endl;
        if (n_cut)
            std::cout << "# Dropped " << n_cut << " samples at gaps, where DIFI allows no padding" << std::endl;
    }

    close(sock);
    zmq_close(sub);
    zmq_ctx_destroy(zmq_ctx);
    return EXIT_SUCCESS;
}
