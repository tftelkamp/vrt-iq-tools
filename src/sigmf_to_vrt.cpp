//
// Copyright 2025 by Thomas Telkamp
//
// SPDX-License-Identifier: MIT
//

#include <boost/format.hpp>
#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/circular_buffer.hpp>

#include <chrono>
#include <complex>
#include <csignal>
#include <fstream>
#include <iostream>
#include <thread>

#include <sys/time.h>

#include <zmq.h>
#include <assert.h>

// VRT
#include <vrt/vrt_init.h>
#include <vrt/vrt_string.h>
#include <vrt/vrt_types.h>
#include <vrt/vrt_util.h>
#include <vrt/vrt_write.h>
#include <vrt/vrt_read.h>

// TCP/UDP
#include <sys/socket.h>
#include <arpa/inet.h>
#include <netinet/in.h>
#include <netinet/tcp.h>
#include <netinet/udp.h>
#include <netdb.h>

// #include <boost/thread/thread.hpp>

#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
// #include <boost/date_time.hpp>

// Short alias for this namespace
namespace pt = boost::property_tree;

// VRT tools functions
#include "vrt-tools.h"

unsigned long long num_total_samps = 0;

int sockfd, connfd;

namespace po = boost::program_options;

// Timestamp adjustment in picoseconds from the metadata of vrt_to_sigmf, in seconds. The current key,
// vrt:timestamp_adjustment, has the VITA 49.0 sign (added to the timestamps). Recordings made before
// that have vrt:time_adjust, with the opposite sign.
static int64_t sigmf_timestamp_adjustment(const pt::ptree& root)
{
    if (auto adjustment = root.get_optional<double>("global.vrt:timestamp_adjustment"))
        return (int64_t)llround(*adjustment * 1e12);
    if (auto adjustment = root.get_optional<double>("global.vrt:time_adjust"))
        return -(int64_t)llround(*adjustment * 1e12);
    return 0;
}

static bool stop_signal_called = false;
void sig_int_handler(int)
{
    stop_signal_called = true;
}

template <typename samp_type> inline float get_abs_val(samp_type t)
{
    return std::fabs(t);
}

inline float get_abs_val(std::complex<int16_t> t)
{
    return std::fabs(t.real());
}

inline float get_abs_val(std::complex<int8_t> t)
{
    return std::fabs(t.real());
}

int main(int argc, char* argv[])
{
    // variables to be set by po
    std::string udp_forward, ref, file, file2, time_cal, type, start_time_str, merge_address_list, merge_port_list, start_at_str;
    std::string ref2, time_cal2, type2, start_time_str2;
    uint16_t port, instance;
    uint32_t stream_id, stream_id2;
    int hwm;
    int16_t gain, gain2;
    double datarate;
    double rate, freq, bw, total_time, setup_time, lo_offset;
    double rate2, freq2, bw2;
    uint64_t cal_time, cal_time2;
    int64_t time_adjust, time_adjust2;
    // measured RF frequency offset in Hz (vrt:rf_frequency_offset), if the recording has one
    boost::optional<double> freq_offset, freq_offset2;
    bool merge;

    FILE *read_ptr;
    FILE *read_ptr_2;

    // setup the program options
    po::options_description desc("Allowed options");
    // clang-format off
    desc.add_options()
        ("help", "help message")
        ("file", po::value<std::string>(&file)->default_value("samples.sigmf-meta"), "name of the SigMF meta file")
        ("file2", po::value<std::string>(&file2), "name of the second SigMF data file (used for dual-chan)")
        ("setup", po::value<double>(&setup_time)->default_value(1.0), "seconds of setup time")
        ("start-time", po::value<std::string>(&start_at_str), "start streaming at given timestamp")
        ("datarate", po::value<double>(&datarate)->default_value(0), "rate of outgoing samples")
        ("dual-chan", "use two SigMF files for dual channel stream (chan0+chan1)")
        ("progress", "periodically display short-term bandwidth")
        ("stats", "show average bandwidth on exit")
        ("null", "run without streaming")
        ("continue", "don't abort on a bad packet")
        ("vrt", "read VRT stream from file")
        ("repeat", "repeat the input file")
        ("instance", po::value<uint16_t>(&instance), "VRT ZMQ instance")
        ("merge", po::value<bool>(&merge)->default_value(true), "Merge another VRT ZMQ stream (SUB connect)")
        ("merge-port", po::value<std::string>(&merge_port_list)->default_value("50011"), "VRT ZMQ merge port")
        ("merge-address", po::value<std::string>(&merge_address_list)->default_value("localhost"), "VRT ZMQ merge address")
        ("port", po::value<uint16_t>(&port)->default_value(50100), "VRT ZMQ port")
        ("hwm", po::value<int>(&hwm)->default_value(10000), "VRT ZMQ HWM")
    ;

    // clang-format on
    po::positional_options_description parser_positional;
    parser_positional.add("file", -1);

    po::variables_map vm;
    po::store(po::command_line_parser(argc, argv).options(desc).positional(parser_positional).run(), vm);
    po::notify(vm);

    // print the help message
    if (vm.count("help")) {
        std::cout << boost::format("SigMF samples to VRT. %s") % desc << std::endl;
        std::cout << std::endl
                  << "This application streams data from a SigMF file "
                     "to VRT.\n"
                  << std::endl;
        return ~0;
    }

    bool bw_summary             = vm.count("progress") > 0;
    bool stats                  = vm.count("stats") > 0;
    bool null                   = vm.count("null") > 0;
    bool continue_on_bad_packet = vm.count("continue") > 0;
    bool dual_chan              = (vm.count("dual-chan")) || (vm.count("file2")) > 0;
    bool repeat                 = vm.count("repeat") > 0;
    bool vrt                    = vm.count("vrt") > 0;
    bool start_at_timestamp     = vm.count("start-time") > 0;

    struct timeval time_now{};
    gettimeofday(&time_now, nullptr);

    // Unix time or ISO 8601, kept to picosecond resolution
    struct vrt_time_ps utc_time = {0, 0};
    if (start_at_timestamp) {
        if (not vrt_parse_time_arg(start_at_str, &utc_time)) {
            std::cerr << "Failed to parse --start-time: " << start_at_str << std::endl;
            exit(1);
        }
        // Print parsed time
        std::cout << "# UTC start time: " << vrt_iso_datetime_ns(utc_time.seconds, utc_time.frac_ps)
                  << std::endl;
    }

    // seed random generator with seconds and microseconds
    srand(time_now.tv_usec + time_now.tv_sec);

    // Create ptree root
    pt::ptree root;

    // Load the json file in this ptree
    std::string meta_filename;
    boost::filesystem::path base_fn_fp(file);
    base_fn_fp.replace_extension(".sigmf-meta");
    meta_filename = base_fn_fp.string();
    pt::read_json(meta_filename, root);

    rate = root.get<double>("global.core:sample_rate", 0);
    bw = root.get<double>("global.vrt:bandwidth", 0);
    gain = root.get<int>("global.vrt:rx_gain", 0);
    ref = root.get<std::string>("global.vrt:reference", "");
    time_cal = root.get<std::string>("global.vrt:time_source", "");
    type = root.get<std::string>("global.core:datatype", "");
    stream_id = root.get<uint32_t>("global.vrt:stream_id", 0);
    cal_time  = root.get<uint64_t>("global.vrt:cal_time", 0);
    time_adjust  = sigmf_timestamp_adjustment(root);
    freq_offset  = root.get_optional<double>("global.vrt:rf_frequency_offset");

    // vrt_to_sigmf writes the integer RF frequency to core:frequency and the
    // fractional part (Hz) to vrt:frac_frequency
    double frac_freq = 0;
    for (auto& item : root.get_child("captures")) {
        frac_freq = item.second.get<double>("vrt:frac_frequency", 0);
        freq = item.second.get<double>("core:frequency") + frac_freq;
        start_time_str = item.second.get<std::string>("core:datetime");
    }

    printf("SigMF meta data:\n");
    printf("    Start time: %s\n", start_time_str.c_str());
    printf("    Sample rate: %i\n", (int)rate);
    printf("    Frequency: %lli\n", (long long int)llround(freq));
    if (frac_freq != 0)
        printf("    Fractional frequency: %e Hz\n", frac_freq);
    printf("    Gain: %i\n", (int)gain);
    printf("    Reference: %s\n", ref.c_str());
    printf("    Time calibration: %s\n", time_cal.c_str());
    printf("    Cal time: %llu\n", (long long unsigned int)cal_time);
    printf("    Timestamp adjustment: %.12f s\n", (double)time_adjust / 1e12);
    if (freq_offset)
        printf("    RF frequency offset: %.6f Hz\n", *freq_offset);
    printf("    Data type: %s\n", type.c_str());
    printf("    Stream ID: %u\n", stream_id);

    // Some Checks

    if (rate == 0 || freq == 0) {
        printf("Frequency and sample rate need to be set.\n");
        exit(1);
    }

    if (not vrt and type != "ci16_le") {
        printf("Only 16 bit complex int data formmat supported (\"ci16_le\")\n");
        exit(1);
    }

    if (datarate == 0)
        datarate = rate;

    // Open data file

    std::string data_filename;
    if (vrt)
        base_fn_fp.replace_extension(".sigmf-vrt");
    else
        base_fn_fp.replace_extension(".sigmf-data");
    data_filename = base_fn_fp.string();

    printf("SigMF Data Filename: %s\n", data_filename.c_str());

    if (data_filename.c_str())
        read_ptr = fopen(data_filename.c_str(),"rb");  // r for read, b for binary

    if (read_ptr == NULL) {
            printf("Not found.\n");
            exit(1);
    }

    if (dual_chan) {
        std::string data_filename_2(data_filename);
        std::string meta_filename_2(meta_filename);
        if (vm.count("file2")) {
            boost::filesystem::path base_fn_fp2(file2);
            base_fn_fp2.replace_extension(".sigmf-meta");
            meta_filename_2 = base_fn_fp2.string();
            base_fn_fp2.replace_extension(".sigmf-data");
            data_filename_2 = base_fn_fp2.string();
        } else {
            boost::replace_all(data_filename_2, "chan0", "chan1");
            boost::replace_all(meta_filename_2, "chan0", "chan1");
        }

        pt::ptree root2;
        pt::read_json(meta_filename_2, root2);

        rate2      = root2.get<double>("global.core:sample_rate", rate);
        bw2        = root2.get<double>("global.vrt:bandwidth", bw);
        gain2      = root2.get<int>("global.vrt:rx_gain", gain);
        ref2       = root2.get<std::string>("global.vrt:reference", ref);
        time_cal2  = root2.get<std::string>("global.vrt:time_source", time_cal);
        type2      = root2.get<std::string>("global.core:datatype", type);
        stream_id2 = root2.get<uint32_t>("global.vrt:stream_id", 2);
        cal_time2  = root2.get<uint64_t>("global.vrt:cal_time", 0);
        time_adjust2  = sigmf_timestamp_adjustment(root2);
        freq_offset2  = root2.get_optional<double>("global.vrt:rf_frequency_offset");

        double frac_freq2 = 0;
        for (auto& item : root2.get_child("captures")) {
            frac_freq2      = item.second.get<double>("vrt:frac_frequency", 0);
            freq2           = item.second.get<double>("core:frequency", freq) + frac_freq2;
            start_time_str2 = item.second.get<std::string>("core:datetime", start_time_str);
        }

        printf("Second SigMF meta data:\n");
        printf("    Start time: %s\n", start_time_str2.c_str());
        printf("    Sample rate: %i\n", (int)rate2);
        printf("    Frequency: %lli\n", (long long int)llround(freq2));
        if (frac_freq2 != 0)
            printf("    Fractional frequency: %e Hz\n", frac_freq2);
        printf("    Gain: %i\n", (int)gain2);
        printf("    Reference: %s\n", ref2.c_str());
        printf("    Time calibration: %s\n", time_cal2.c_str());
        printf("    Cal time: %llu\n", (long long unsigned int)cal_time2);
        printf("    Timestamp adjustment: %.12f s\n", (double)time_adjust2 / 1e12);
        if (freq_offset2)
            printf("    RF frequency offset: %.6f Hz\n", *freq_offset2);
        printf("    Data type: %s\n", type2.c_str());
        printf("    Stream ID: %u\n", stream_id2);

        printf("Second SigMF Data Filename: %s\n", data_filename_2.c_str());
        read_ptr_2 = fopen(data_filename_2.c_str(),"rb");  // r for read, b for binary
        if (read_ptr_2 == NULL) {
            printf("Not found.\n");
            exit(1);
        }
    }

    size_t samps_per_buff = VRT_SAMPLES_PER_PACKET;

    double time_requested = total_time;

    uint32_t buffer[VRT_DATA_PACKET_SIZE];

    bool first_frame = true;

    struct vrt_packet p;
    vrt_init_packet(&p);

    /* Warn if not standards compliant */
    if (vrt_is_platform_little_endian()) {
        printf("Warning: little endian support is work in progress.\n");
    }

    /* VRT init */
    vrt_init_data_packet(&p);

    // p.fields.stream_id = stream_id;

    // ZMQ
    if ((vm.count("instance") > 0)) {
        port = DEFAULT_MAIN_PORT + MAX_CHANNELS*instance;
    }

    void *zmq_server;

    void *context = zmq_ctx_new();
    void *responder = zmq_socket(context, ZMQ_PUB);
    int rc = zmq_setsockopt (responder, ZMQ_SNDHWM, &hwm, sizeof hwm);
    assert(rc == 0);

    std::string connect_string = "tcp://*:" + std::to_string(port);
    rc = zmq_bind(responder, connect_string.c_str());
    assert (rc == 0);
    zmq_server = responder;

    // Sleep setup time
    std::this_thread::sleep_for(std::chrono::milliseconds(int64_t(1000 * setup_time)));

    std::signal(SIGINT, &sig_int_handler);
    std::cout << "Press Ctrl + C to stop streaming..." << std::endl;

    // time keeping
    auto start_time = std::chrono::steady_clock::now();

    // Track time and samps between updating the BW summary
    auto last_update                     = start_time;
    auto last_context                    = start_time;
    unsigned long long last_update_samps = 0;

    // Run this loop until either time expired (if a duration was given), until
    // the requested number of samples were collected (if such a number was
    // given), or until Ctrl-C was pressed.

    uint64_t frame_count = 0;
    uint32_t num_words_read=0;

    uint32_t first_word;
    std::complex<short> samples[VRT_SAMPLES_PER_PACKET];

    struct vrt_time_ps time_first_sample;

    if (not vrt_parse_iso_datetime_ns(start_time_str, &time_first_sample)) {
        std::cerr << "Failed to parse core:datetime: " << start_time_str << std::endl;
        exit(1);
    }

    /* Sample index of the first sample read, counted from the start of the
     * recording. Non-zero when --start-time seeks into the file. */
    uint64_t first_sample_offset = 0;

    auto vrt_time = time_first_sample;

    /* The second recording keeps its own start time: its packets are time
     * stamped from it, so a receiver sees when its samples were taken. */
    struct vrt_time_ps time_first_sample_2 = time_first_sample;
    if (dual_chan and not vrt
        and not vrt_parse_iso_datetime_ns(start_time_str2, &time_first_sample_2)) {
        std::cerr << "Failed to parse core:datetime: " << start_time_str2 << std::endl;
        exit(1);
    }
    auto vrt_time_2 = time_first_sample_2;

    if (start_at_timestamp) {
        if (vrt) {
            printf("--start-time is not supported with --vrt\n");
            exit(1);
        }
        uintmax_t datafilesize = boost::filesystem::file_size(data_filename);

        /* Distance to seek, in picoseconds, so a sub-microsecond --start-time
         * still lands on the right sample. */
        const __int128 seek_ps = ((__int128)utc_time.seconds - time_first_sample.seconds) * VRT_PS_PER_SECOND +
                                 (__int128)utc_time.frac_ps - time_first_sample.frac_ps;

        if (seek_ps < 0) {
            printf("--start-time is before the start of the recording\n");
            exit(1);
        }

        int64_t seek_samples = (int64_t)((seek_ps * (__int128)llround(rate)) / (__int128)VRT_PS_PER_SECOND);
        int64_t seek_bytes = seek_samples * 4;  // 4 bytes per sample (ci16_le)

        if (seek_bytes >= (int64_t)datafilesize) {
            printf("--start-time is past the end of the recording\n");
            exit(1);
        }

        fseek(read_ptr, seek_bytes, SEEK_SET);
        if (dual_chan) {
            fseek(read_ptr_2, seek_bytes, SEEK_SET);
        }

        /* The seek lands on a sample boundary, which is not exactly the
         * requested time: report the time of the sample actually reached. */
        first_sample_offset = (uint64_t)seek_samples;
        vrt_time = vrt_time_add_samples(time_first_sample, first_sample_offset, rate);
    }

    // trigger context update
    last_context -= std::chrono::seconds(4*VRT_CONTEXT_INTERVAL);

    uint64_t update_interval = 1e6*samps_per_buff/datarate;

    printf("Update interval: %llu\n", (long long unsigned int)update_interval);

    // Merge
    std::vector<void*>merge_zmq;
    if (merge) {
        std::vector<std::string>merge_address_strings;
        std::vector<std::string>merge_port_strings;

        std::vector<std::string>merge_addresses;
        std::vector<uint16_t>merge_ports;

        boost::split(merge_address_strings, merge_address_list, boost::is_any_of("\"',"));
        boost::split(merge_port_strings, merge_port_list, boost::is_any_of("\"',"));
        for (size_t i = 0; i < merge_address_strings.size(); i++) {
            merge_addresses.push_back(merge_address_strings[i]);
        }
        for (size_t i = 0; i < merge_port_strings.size(); i++) {
            merge_ports.push_back(std::stod(merge_port_strings[i]));
        }

        size_t number_of_mergers = merge_addresses.size() > merge_ports.size() ? merge_addresses.size() : merge_ports.size();

        for (size_t i = 0; i < number_of_mergers; i++) {

            uint16_t merge_port = (merge_ports.size() > i) ? merge_ports[i] : merge_ports[0];
            std::string merge_address = (merge_addresses.size() > i) ? merge_addresses[i] : merge_addresses[0];

            merge_zmq.push_back(zmq_socket(context, ZMQ_SUB));

            std::string connect_string = "tcp://" + merge_address + ":" + std::to_string(merge_port);
            rc = zmq_connect(merge_zmq[i], connect_string.c_str());
            assert(rc == 0);
            zmq_setsockopt(merge_zmq[i], ZMQ_SUBSCRIBE, "", 0);
        }
    }

    // flush merge queue
    if (merge)
        for (size_t m = 0; m < merge_zmq.size(); m++)
            while ( zmq_recv(merge_zmq[m], buffer, 100000, ZMQ_NOBLOCK) > 0 ) { }

    while (not stop_signal_called) {

        const auto now = std::chrono::steady_clock::now();

        // wait
        auto wait_time = start_time + std::chrono::microseconds(frame_count*update_interval) - now;

        std::this_thread::sleep_for(wait_time);

        const auto time_since_last_context = now - last_context;
        if (not vrt and time_since_last_context > std::chrono::milliseconds(VRT_CONTEXT_INTERVAL)) {

            last_context = now;

            const uint64_t first_sample = first_sample_offset + frame_count*samps_per_buff;

            vrt_time = vrt_time_add_samples(time_first_sample, first_sample, rate);
            vrt_time_2 = vrt_time_add_samples(time_first_sample_2, first_sample, rate);

            // VITA 49.2
            /* Initialize to reasonable values */
            struct vrt_packet pc;
            vrt_init_packet(&pc);

            /* VRT Configure. Note that context packets cannot have a trailer word. */
            vrt_init_context_packet(&pc);

            pc.fields.integer_seconds_timestamp = vrt_time.seconds;
            pc.fields.fractional_seconds_timestamp = vrt_time.frac_ps;

            pc.fields.stream_id = 1;

            pc.if_context.bandwidth                         = bw;
            pc.if_context.sample_rate                       = rate;
            pc.if_context.rf_reference_frequency            = freq;
            if (freq_offset) {
                pc.if_context.has.rf_reference_frequency_offset = true;
                pc.if_context.rf_reference_frequency_offset     = *freq_offset;
            }
            pc.if_context.if_reference_frequency            = 0; // Zero-IF
            pc.if_context.gain.stage1                       = gain;
            pc.if_context.gain.stage2                       = 0;

            pc.if_context.state_and_event_indicators.reference_lock = (bool)(ref=="external") ? true : false;

            pc.if_context.state_and_event_indicators.calibrated_time = (bool)(time_cal=="external" || time_cal=="pps") ? true : false;

            if (cal_time != 0) {
                pc.if_context.has.timestamp_calibration_time = true;
                pc.if_context.timestamp_calibration_time     = cal_time;
            }

            if (time_adjust != 0) {
                pc.if_context.has.timestamp_adjustment = true;
                pc.if_context.timestamp_adjustment     = time_adjust;
            }

            pc.header.packet_count = vrt_next_context_count(pc.fields.stream_id);
            int32_t rv = vrt_write_packet(&pc, buffer, VRT_DATA_PACKET_SIZE, true);
            if (rv < 0) {
                fprintf(stderr, "Failed to write packet: %s\n", vrt_string_error(rv));
            }
            zmq_send (zmq_server, buffer, rv*4, 0);

            if (dual_chan) {
                struct vrt_packet pc2;
                vrt_init_packet(&pc2);
                vrt_init_context_packet(&pc2);

                pc2.fields.integer_seconds_timestamp    = vrt_time_2.seconds;
                pc2.fields.fractional_seconds_timestamp = vrt_time_2.frac_ps;

                pc2.fields.stream_id = 2;

                pc2.if_context.bandwidth                         = bw2;
                pc2.if_context.sample_rate                       = rate2;
                pc2.if_context.rf_reference_frequency            = freq2;
                if (freq_offset2) {
                    pc2.if_context.has.rf_reference_frequency_offset = true;
                    pc2.if_context.rf_reference_frequency_offset     = *freq_offset2;
                }
                pc2.if_context.if_reference_frequency            = 0;
                pc2.if_context.gain.stage1                       = gain2;
                pc2.if_context.gain.stage2                       = 0;

                pc2.if_context.state_and_event_indicators.reference_lock =
                    (bool)(ref2 == "external") ? true : false;
                pc2.if_context.state_and_event_indicators.calibrated_time =
                    (bool)(time_cal2 == "external" || time_cal2 == "pps") ? true : false;

                if (cal_time2 != 0) {
                    pc2.if_context.has.timestamp_calibration_time = true;
                    pc2.if_context.timestamp_calibration_time     = cal_time2;
                }

                if (time_adjust2 != 0) {
                    pc2.if_context.has.timestamp_adjustment = true;
                    pc2.if_context.timestamp_adjustment     = time_adjust2;
                }

                pc2.header.packet_count = vrt_next_context_count(pc2.fields.stream_id);
                rv = vrt_write_packet(&pc2, buffer, VRT_DATA_PACKET_SIZE, true);
                if (rv < 0) {
                    fprintf(stderr, "Failed to write packet: %s\n", vrt_string_error(rv));
                }
                zmq_send(zmq_server, buffer, rv*4, 0);
            }

        }

        // Merge
        if (merge) {
            int mergelen;
            for (size_t m = 0; m < merge_zmq.size(); m++) {
                while ( (mergelen = zmq_recv(merge_zmq[m], buffer, 100000, ZMQ_NOBLOCK)) > 0  ) {
                    zmq_msg_t msg;
                    zmq_msg_init_size (&msg, mergelen);
                    memcpy (zmq_msg_data(&msg), buffer, mergelen);
                    zmq_msg_send(&msg, zmq_server, 0);
                    zmq_msg_close(&msg);
                }
            }
        }

        // Read
        if (not vrt and fread(samples, sizeof(samples), 1, read_ptr) == 1) {

            num_words_read = samps_per_buff;

            const uint64_t first_sample = first_sample_offset + frame_count*samps_per_buff;

            vrt_time = vrt_time_add_samples(time_first_sample, first_sample, rate);
            vrt_time_2 = vrt_time_add_samples(time_first_sample_2, first_sample, rate);

            if (first_frame) {
                std::cout << boost::format(
                                 "First frame: %u samples, %u full secs, %.09f frac secs")
                                 % (num_words_read) % vrt_time.seconds
                                 % ((double)vrt_time.frac_ps/1e12)
                          << std::endl;
                first_frame = false;
            }

            p.fields.stream_id = 1;
            p.body = samples;
            p.header.packet_count = (uint8_t)frame_count%16;
            p.fields.integer_seconds_timestamp = vrt_time.seconds;
            p.fields.fractional_seconds_timestamp = vrt_time.frac_ps;

            zmq_msg_t msg;
            int rc = zmq_msg_init_size (&msg, VRT_DATA_PACKET_SIZE*4);

            int32_t rv = vrt_write_packet(&p, zmq_msg_data(&msg), VRT_DATA_PACKET_SIZE, true);

            zmq_msg_send(&msg, zmq_server, 0);
            zmq_msg_close(&msg);

            if (dual_chan) {
                if (fread(samples, sizeof(samples), 1, read_ptr_2) == 1) {
                    p.fields.stream_id = 2;
                    p.body = samples;
                    p.header.packet_count = (uint8_t)frame_count%16;
                    p.fields.integer_seconds_timestamp = vrt_time_2.seconds;
                    p.fields.fractional_seconds_timestamp = vrt_time_2.frac_ps;

                    zmq_msg_t msg;
                    int rc = zmq_msg_init_size (&msg, VRT_DATA_PACKET_SIZE*4);

                    int32_t rv = vrt_write_packet(&p, zmq_msg_data(&msg), VRT_DATA_PACKET_SIZE, true);

                    zmq_msg_send(&msg, zmq_server, 0);
                    zmq_msg_close(&msg);
                } else {
                    if (repeat)
                        rewind(read_ptr_2);
                    else
                        break;
                }
            }

            frame_count++;

            if (bw_summary) {
                last_update_samps += num_words_read;
                const auto time_since_last_update = now - last_update;
                if (time_since_last_update > std::chrono::seconds(1)) {

                    const double time_since_last_update_s =
                        std::chrono::duration<double>(time_since_last_update).count();
                    const double rate = double(last_update_samps) / time_since_last_update_s;
                    std::cout << "\t" << (rate / 1e6) << " Msps, ";

                    last_update_samps = 0;
                    last_update       = now;

                    float sum_i = 0;
                    uint32_t clip_i = 0;

                    double datatype_max = 32768.;

                    for (int i=0; i<samps_per_buff; i++ ) {
                        auto sample_i = get_abs_val(samples[i]);
                        sum_i += sample_i;
                        if (sample_i > datatype_max*0.99)
                            clip_i++;
                    }
                    sum_i = sum_i/10000;
                    std::cout << boost::format("%.0f") % (100.0*log2(sum_i)/log2(datatype_max)) << "% I (";
                    std::cout << boost::format("%.0f") % ceil(log2(sum_i)+1) << " of ";
                    std::cout << (int)ceil(log2(datatype_max)+1) << " bits), ";
                    std::cout << "" << boost::format("%.0f") % (100.0*clip_i/10000) << "% I clip.";
                    std::cout << std::endl;

                }
            }
        } else if (vrt and fread(&first_word, sizeof(first_word), 1, read_ptr) == 1) {
            uint16_t words = ntohl(first_word);
            uint32_t type = ntohl(first_word)>>28;
            if (type == 1)
                frame_count++;
            fseek(read_ptr, -sizeof(uint32_t), SEEK_CUR );
            if (words <= VRT_DATA_PACKET_SIZE && fread(buffer, words*sizeof(uint32_t), 1, read_ptr) == 1)
                zmq_send (zmq_server, buffer, words*sizeof(uint32_t), 0);
        } else {
            printf("no more samples in data file\n");
            if (repeat) {
                rewind(read_ptr);
                frame_count = 0;
                start_time = std::chrono::steady_clock::now();
                last_context -= std::chrono::seconds(4*VRT_CONTEXT_INTERVAL);
            }
            else
                break;
        }
    }

    const auto actual_stop_time = std::chrono::steady_clock::now();


    if (stats and not vrt) {
        std::cout << std::endl;
        const double actual_duration_seconds =
            std::chrono::duration<float>(actual_stop_time - start_time).count();

        std::cout << boost::format("Received %d samples in %f seconds.") % num_total_samps
                         % actual_duration_seconds
                  << std::endl;
        const double rate = (double)num_total_samps / actual_duration_seconds;
        std::cout << (rate / 1e6) << " Msps." << std::endl;
    }

    /* clean up */
    fclose(read_ptr);

    // Sleep setup time
    std::this_thread::sleep_for(std::chrono::milliseconds(int64_t(1000 * setup_time)));

    // finished
    std::cout << std::endl << "Done!" << std::endl << std::endl;

    return EXIT_SUCCESS;
}
