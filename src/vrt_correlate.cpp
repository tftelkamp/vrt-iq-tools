#include <zmq.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <unistd.h>

#include <boost/format.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/thread/thread.hpp>

#include <chrono>
#include <complex>
#include <csignal>
#include <fstream>
#include <iostream>
#include <thread>

// VRT
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <string.h>

#include <vrt/vrt_read.h>
#include <vrt/vrt_string.h>
#include <vrt/vrt_types.h>
#include <vrt/vrt_util.h>

#include <cmath>
#include <complex.h>
#include <fftw3.h>

#include "vrt-tools.h"
#include "dt-extended-context.h"
#include "tracker-extended-context.h"

namespace po = boost::program_options;

const double pi = std::acos(-1.0);
const std::complex<double> complexi(0.0, 1.0);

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

    // FFTW
    fftw_plan fft_plan[2];
    fftw_plan ifft_plan;

    uint32_t num_bins;

    // variables to be set by po
    std::string file, type, zmq_address, fringe_stop_address, channel_list, site1, site2, object;
    size_t num_requested_samples;
    uint32_t bins;
    int gain;
    double total_time;
    uint16_t port, instance;
    uint16_t buffer_depth;
    uint32_t channel;
    uint32_t integrations;
    int hwm;
    float amplitude;
    float bin_size, integration_time = 0.0;

    bool normalize;
    bool ecsv;

    double delta_range = 0;
    double delta_range_dot = 0;
    double cable_delay = 0;
    double clock_offset = 0;
    double clock_offset_1 = 0;
    double clock_offset_2 = 0;
    double delay_correction = 0;
    double clock_delay = 0;
    double phase_offset = 0;
    // offset (Hz) of the actual RF frequency from the integer RF frequency per
    // site: the fractional RF frequency of the VRT stream, or --f1/--f2
    double freq_offset_1 = 0;
    double freq_offset_2 = 0;
    // time of the first sample of site 1 minus that of site 2 in packets that
    // are correlated together (s): the streams are paired by sample index,
    // so a difference in start time is a delay. It shifts the samples only:
    // when a recording started does not change the phase of its local
    // oscillator, so it gets no RF phase.
    double start_offset = 0;
    bool start_offset_known = false;
    uint64_t start_offset_warnings = 0;

    double range_u = 0;
    double range_v = 0;

    std::complex<double> clock_phase = 1;

    double current_delta_range = 0;

    const double c = 299792458.0;

    double t0 = 0;
    double t_ephem = 0;

    double current_delay;
    double fractional_delay;
    double current_delay_samples;
    int32_t current_sample_delay;

    std::complex<int16_t> **iq_samples;
    uint32_t write_head[2];
    uint32_t buf_size, buf_mask;
    std::complex<double> **signal;
    std::complex<double> **fft_result;
    std::complex<double> *xcorr;
    std::complex<double> *xcorr_integrated;
    std::complex<double> *xcorr_time;
    std::complex<double> *fft_x_integrated;
    std::complex<double> *fft_y_integrated;
    double *signal_mag;

    // setup the program options
    po::options_description desc("Allowed options");
    // clang-format off

    desc.add_options()
        ("help", "help message")
        ("nsamps", po::value<size_t>(&num_requested_samples)->default_value(0), "total number of samples to receive")
        ("duration", po::value<double>(&total_time)->default_value(0), "total number of seconds to receive")
        ("channel", po::value<std::string>(&channel_list)->default_value("0,1"), "which VRT channel(s) to use (specify \"0\", \"1\", \"0,1\", etc)")
        ("int-second", "align start of reception to integer second")
        ("num-bins", po::value<uint32_t>(&num_bins)->default_value(1000), "number of bins")
        ("integration-time", po::value<float>(&integration_time)->default_value(1.0), "integration time (seconds)")
        ("amplitude", po::value<float>(&amplitude)->default_value(1), "amplitude correction of first channel")
        ("delta-range", po::value<double>(&delta_range)->default_value(0), "delta range (m)")
        ("delta-range-dot", po::value<double>(&delta_range_dot)->default_value(0), "delate range dot (m/s)")
        ("cable-delay", po::value<double>(&cable_delay)->default_value(0), "delay offset (s)")
        ("clock-offset", po::value<double>(&clock_offset)->default_value(0), "total clock offset")
        ("c1", po::value<double>(&clock_offset_1)->default_value(0), "clock offset site 1")
        ("c2", po::value<double>(&clock_offset_2)->default_value(0), "clock offset site 2")
        ("f1", po::value<double>(&freq_offset_1), "RF frequency offset site 1 (Hz), overrides the fractional RF frequency of the VRT stream")
        ("f2", po::value<double>(&freq_offset_2), "RF frequency offset site 2 (Hz), overrides the fractional RF frequency of the VRT stream")
        ("s1", po::value<std::string>(&site1), "name of site 1")
        ("s2", po::value<std::string>(&site2), "name of site 2")
        ("object", po::value<std::string>(&object), "name of object")
        ("phase-offset", po::value<double>(&phase_offset)->default_value(0), "phase offset between channels (degrees)")
        ("buffer-depth", po::value<uint16_t>(&buffer_depth)->default_value(10), "Correlation buffer depth in VRT frames")
        ("fringe-host", po::value<std::string>(&fringe_stop_address)->default_value("127.0.0.1"), "fringe stopper host/address")
        ("correlation", "output cross-correlation instead of cross-spectrum")
        ("all-hands", "output all hands (xy, xx, yy)")
        ("normalize", po::value<bool>(&normalize)->default_value(true), "normalize cross-spectrum/cross-correlation")
        ("null", "run without writing to file")
        ("ecsv", po::value<bool>(&ecsv)->default_value(true)->implicit_value(true), "output in ECSV format (Astropy)")
        ("continue", "don't abort on a bad packet")
        ("instance", po::value<uint16_t>(&instance), "VRT ZMQ instance")
        ("address", po::value<std::string>(&zmq_address)->default_value("127.0.0.1"), "VRT ZMQ address")
        ("port", po::value<uint16_t>(&port)->default_value(50100), "VRT ZMQ port")
        ("hwm", po::value<int>(&hwm)->default_value(10000), "VRT ZMQ HWM")

    ;
    // clang-format on
    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    // print the help message
    if (vm.count("help")) {
        std::cout << boost::format("VRT correlator. %s") % desc << std::endl;
        std::cout << std::endl
                  << "This application correlates data from "
                     "a dual channel VRT stream.\n"
                  << std::endl;
        return ~0;
    }

    bool stats                  = vm.count("stats") > 0;
    bool null                   = vm.count("null") > 0;
    bool continue_on_bad_packet = vm.count("continue") > 0;
    bool int_second             = (bool)vm.count("int-second");
    // bool dt_trace               = vm.count("dt-trace") > 0;
    bool correlation            = vm.count("correlation") > 0;
    bool all_hands              = vm.count("all-hands") > 0;
    bool use_fringe_stopper     = (vm.count("object") > 0) && (vm.count("s1") > 0) && (vm.count("s2") > 0);

    context_type vrt_context[2];
    init_context(&vrt_context[0]);
    init_context(&vrt_context[1]);
    context_type vrt_context_proc;
    init_context(&vrt_context_proc);
    uint32_t contexts_received = 0;

    dt_ext_context_type dt_ext_context;
    tracker_ext_context_type tracker_ext_context;

    packet_type vrt_packet;

    // detect which channels to use
    std::vector<std::string> channel_strings;
    std::vector<size_t> channel_nums;
    boost::split(channel_strings, channel_list, boost::is_any_of("\"',"));
    for (size_t ch = 0; ch < channel_strings.size(); ch++) {
        size_t chan = std::stoi(channel_strings[ch]);
        channel_nums.push_back(std::stoi(channel_strings[ch]));
        vrt_packet.channel_filt |= 1<<std::stoi(channel_strings[ch]);
    }

    if (channel_nums.size() != 2) {
        printf("Only 2 channels supported.\n");
        exit(1);
    }

    // ZMQ
    if ((vm.count("instance") > 0)) {
        port = DEFAULT_MAIN_PORT + MAX_CHANNELS*instance;
    }

    void *context = zmq_ctx_new();

    void *subscriber = zmq_socket(context, ZMQ_SUB);
    int rc = zmq_setsockopt (subscriber, ZMQ_RCVHWM, &hwm, sizeof hwm);
    std::string connect_string = "tcp://" + zmq_address + ":" + std::to_string(port);
    rc = zmq_connect(subscriber, connect_string.c_str());
    assert(rc == 0);
    zmq_setsockopt(subscriber, ZMQ_SUBSCRIBE, "", 0);

    int data_port = 70001;

    void *zmq_client = zmq_socket(context, ZMQ_DEALER);
    rc = zmq_setsockopt (zmq_client, ZMQ_RCVHWM, &hwm, sizeof hwm);
    connect_string = "tcp://" + fringe_stop_address + ":" + std::to_string(data_port);
    rc = zmq_connect(zmq_client, connect_string.c_str());
    assert(rc == 0);

    // Initialize fringe stopper

    if (use_fringe_stopper) {
        char message[1024] = "";
        zmq_msg_t msg;
        snprintf(message, 1024, "%u %s %s %s",
            (unsigned int)0,
            site1.c_str(),
            site2.c_str(),
            object.c_str()
        );
    
        zmq_msg_init_size(&msg, strlen(message));
        memcpy(zmq_msg_data(&msg), message, strlen(message));
        zmq_msg_send(&msg, zmq_client, ZMQ_DONTWAIT);
        zmq_msg_close(&msg);
    }

    bool first_frame = true;

    // time keeping
    auto start_time = std::chrono::steady_clock::now();
    auto stop_time =
        start_time + std::chrono::milliseconds(int64_t(1000 * total_time));

    uint32_t buffer[ZMQ_BUFFER_SIZE];
    char fringe_stop_buffer[2000];

    unsigned long long num_total_samps = 0;

    // Track time and samps between updating the BW summary
    auto last_update                     = start_time;
    auto last_req                        = start_time;
    unsigned long long last_update_samps = 0;

    // trigger context update
    last_req -= std::chrono::seconds(1);

    bool start_rx = false;
    uint64_t last_fractional_seconds_timestamp = 0;

    uint32_t signal_pointer = 0;

    bool first_block = true;
    uint32_t integration_counter = 0;
    int64_t integration_start_seconds = 0;
    int64_t integration_start_frac_seconds = 0;
    double integration_start_u = 0;
    double integration_start_v = 0;
    double integration_start_delta_range = 0;

    // timestamp of the most recent station 1 (channel 0) data packet: time tags
    // refer to station 1, and the two streams do not have to share a timestamp
    int64_t ch0_integer_seconds_timestamp = 0;
    int64_t ch0_fractional_seconds_timestamp = 0;
    bool ch0_timestamp_seen = false;

    // Time of the most recent station 1 packet minus that of this station 2
    // packet (s): packets are paired in the order they arrive.
    auto packet_start_offset = [&](const packet_type& p) {
        const int64_t diff_ps =
            (ch0_integer_seconds_timestamp - (int64_t)p.integer_seconds_timestamp) * 1000000000000LL +
            (ch0_fractional_seconds_timestamp - (int64_t)p.fractional_seconds_timestamp);
        return (double)diff_ps/1e12;
    };

    while (not stop_signal_called
           and (num_requested_samples > num_total_samps or num_requested_samples == 0) ) {

        zmq_pollitem_t items[2] = {
            { subscriber,  0, ZMQ_POLLIN, 0 },
            { zmq_client,  0, ZMQ_POLLIN, 0 }
        };
        zmq_poll(items, 2, 1);

        if (use_fringe_stopper & items[1].revents & ZMQ_POLLIN) {
            int fringe_stop_len = zmq_recv(zmq_client, fringe_stop_buffer, sizeof(fringe_stop_buffer) - 1, 0);
            if (fringe_stop_len > 0) {
                fringe_stop_buffer[fringe_stop_len] = 0;
                double values[10];
                char *pt;
                pt = strtok (fringe_stop_buffer,",");
                uint32_t item = 0;
                while (pt != NULL) {
                    values[item] = atof(pt);
                    pt = strtok (NULL, ",");
                    item++;
                }
                if (values[0] == 0) {
                    if (values[1] != 0)
                        t_ephem = values[1]+values[2]/1e12;
                    delta_range = values[3];
                    delta_range_dot = values[4];
                    range_u = values[5];
                    range_v = values[6];
                } else {
                    printf("# ERROR: fringe stopper not initialized\n");
                    exit(1);
                }

                // for next FFT
                current_delay_samples = (double)vrt_context[0].sample_rate*(current_delta_range/c + cable_delay + clock_delay + start_offset);
                current_sample_delay = (int32_t)floor(current_delay_samples+0.5);
                fractional_delay = current_delay_samples - (double)current_sample_delay;
            }
        }

        if (not (items[0].revents & ZMQ_POLLIN))
            continue;

        int len = zmq_recv(subscriber, buffer, ZMQ_BUFFER_SIZE, 0);

        const auto now = std::chrono::steady_clock::now();

        if (not vrt_process(buffer, sizeof(buffer), &vrt_context_proc, &vrt_packet)) {
            printf("Not a Vita49 packet?\n");
            continue;
        }

        if (not vrt_packet.context and not vrt_packet.data)
            continue;

        uint32_t ch = 0;
        for(ch = 0; ch<channel_nums.size(); ch++)
            if (vrt_packet.stream_id & (1 << channel_nums[ch]) )
                break;

        uint32_t channel = channel_nums[ch];

        if (vrt_packet.context) {
            vrt_context[ch] = vrt_context_proc;
            contexts_received |= (1 << ch);
        }

        if (vrt_packet.extended_context) {
            dt_process(buffer, sizeof(buffer), &vrt_packet, &dt_ext_context);
        }

        // Before correlating, measure the start offset between the streams
        // from a station 2 packet and the station 1 packet before it.
        if (not start_rx and vrt_packet.data) {
            if (ch == 0) {
                ch0_integer_seconds_timestamp    = (int64_t)vrt_packet.integer_seconds_timestamp;
                ch0_fractional_seconds_timestamp = (int64_t)vrt_packet.fractional_seconds_timestamp;
                ch0_timestamp_seen = true;
            } else if (ch0_timestamp_seen) {
                start_offset = packet_start_offset(vrt_packet);
                start_offset_known = true;
            }
        }

        if (not start_rx and (contexts_received == 0x3) and start_offset_known) {

            // The correlator reads payloads as ci16.
            for (size_t c = 0; c < channel_nums.size(); c++) {
                if (vrt_context[c].data_item_size != 16) {
                    fprintf(stderr, "# Error: channel %zu carries %u-bit samples, "
                                    "vrt_correlate requires 16-bit. Insert "
                                    "'vrt_quantize --unpack' ahead of it.\n",
                            channel_nums[c], vrt_context[c].data_item_size);
                    exit(1);
                }
            }

            if (!ecsv) {
                vrt_print_context(&vrt_context[0]);
                vrt_print_context(&vrt_context[1]);
            }
            start_rx = true;

            integrations = (uint32_t)round((double)integration_time/((double)num_bins/(double)vrt_context[0].sample_rate));

            if (total_time > 0)
                num_requested_samples = 2 * total_time * vrt_context[0].sample_rate; // 2 channels

            iq_samples = (std::complex<int16_t> **) malloc(sizeof(std::complex<int16_t>*)*channel_nums.size());
            signal = (std::complex<double> **) malloc(sizeof(std::complex<double>*)*channel_nums.size());
            fft_result = (std::complex<double> **) malloc(sizeof(std::complex<double>*)*channel_nums.size());

            for (size_t ch=0; ch < channel_nums.size(); ch++)
                signal[ch] = (std::complex<double>*) fftw_malloc(sizeof(std::complex<double>) * num_bins);

            // The ring buffer also has to reach back over the start offset.
            const double start_offset_samples = fabs(start_offset)*(double)vrt_context[0].sample_rate;
            const double max_start_offset_samples = 64.0*1024*1024;
            if (start_offset_samples > max_start_offset_samples) {
                fprintf(stderr, "# Error: the streams start %.6f s apart, more than %.0f samples; "
                                "align the recordings first (sigmf_to_vrt --start-time).\n",
                        start_offset, max_start_offset_samples);
                exit(1);
            }
            uint32_t buf_needed = VRT_SAMPLES_PER_PACKET * (buffer_depth + 1) + (uint32_t)ceil(start_offset_samples);
            buf_size = 1;
            while (buf_size < buf_needed) buf_size <<= 1;
            buf_mask = buf_size - 1;
            write_head[0] = write_head[1] = 0;

            for (size_t ch=0; ch < channel_nums.size(); ch++)
                iq_samples[ch] = (std::complex<int16_t>*) calloc(buf_size, sizeof(std::complex<int16_t>));

            for (size_t ch=0; ch < channel_nums.size(); ch++)
                fft_result[ch] = (std::complex<double>*) fftw_malloc(sizeof(std::complex<double>) * num_bins);

            xcorr_time = (std::complex<double>*) fftw_malloc(sizeof(std::complex<double>) * num_bins);

            xcorr = (std::complex<double>*) fftw_malloc(sizeof(std::complex<double>) * num_bins);
            xcorr_integrated = (std::complex<double>*) fftw_malloc(sizeof(std::complex<double>) * num_bins);
            fft_x_integrated = (std::complex<double>*) fftw_malloc(sizeof(std::complex<double>) * num_bins);
            fft_y_integrated = (std::complex<double>*) fftw_malloc(sizeof(std::complex<double>) * num_bins);
            signal_mag = (double*)calloc(num_bins, sizeof(double));

            for (uint32_t i = 0; i < num_bins; i++) {
                xcorr_integrated[i] = 0;
                fft_x_integrated[i] = 0;
                fft_y_integrated[i] = 0;
                signal_mag[i] = 0;
            }

            for (size_t ch=0; ch < channel_nums.size(); ch++)
                fft_plan[ch] = fftw_plan_dft_1d(
                    num_bins,
                    reinterpret_cast<fftw_complex*>(signal[ch]),
                    reinterpret_cast<fftw_complex*>(fft_result[ch]),
                    FFTW_FORWARD,
                    FFTW_ESTIMATE
                );

            ifft_plan = fftw_plan_dft_1d(
                num_bins,
                reinterpret_cast<fftw_complex*>(xcorr_integrated),
                reinterpret_cast<fftw_complex*>(xcorr_time),
                FFTW_BACKWARD,
                FFTW_ESTIMATE
            );

            if (clock_offset == 0) {
                clock_offset = -clock_offset_1 + clock_offset_2;
            }

            // A frequency offset shifts only the local oscillator, not the
            // sample clock: it is corrected as a phase rate, without a delay.
            if (not vm.count("f1"))
                freq_offset_1 = vrt_context[0].rf_frac_freq;
            if (not vm.count("f2"))
                freq_offset_2 = vrt_context[1].rf_frac_freq;

            if ((vrt_context[0].timestamp_calibration_time != 0) && (vrt_context[1].timestamp_calibration_time != 0)) {
                int64_t seconds = vrt_context[0].integer_seconds_timestamp;
                int64_t frac_seconds = vrt_context[0].fractional_seconds_timestamp;

                delay_correction = -clock_offset_1*(seconds+frac_seconds/1e12 - vrt_context[0].timestamp_calibration_time) +
                                    clock_offset_2*(seconds+frac_seconds/1e12 - vrt_context[1].timestamp_calibration_time);       
            }

            bin_size = (double)vrt_context[0].sample_rate/(double)num_bins;

            // RF frequency (Hz) of cross spectrum column i: the spectra are
            // written in FFT order, DC first, then the positive and after
            // them the negative frequencies.
            auto bin_frequency = [&](int32_t i) {
                const int32_t k = (i < (int32_t)((num_bins + 1)/2)) ? i : i - (int32_t)num_bins;
                return (double)vrt_context[0].rf_freq + (double)k*(double)vrt_context[0].sample_rate/(double)num_bins;
            };

            // Lag (s) of cross-correlation column i: the inverse FFT output is
            // in the same order, lag 0 first, then the positive and after
            // them the negative lags.
            auto bin_lag = [&](int32_t i) {
                const int32_t k = (i < (int32_t)((num_bins + 1)/2)) ? i : i - (int32_t)num_bins;
                return (double)k/(double)vrt_context[0].sample_rate;
            };

            if (!ecsv) {
                printf("# Correlation parameters:\n");
                printf("#    Mode: %s\n", correlation ? "cross-correlation" : "cross-spectrum");
                printf("#    Bins: %u\n", num_bins);
                printf("#    Bin size [Hz]: %.2f\n", ((double)vrt_context[0].sample_rate)/((double)num_bins));
                printf("#    Integrations: %u\n", integrations);
                printf("#    Integration Time [sec]: %.2f\n", (double)integrations*(double)num_bins/(double)vrt_context[0].sample_rate);
                printf("#    Frequency offset site 1 [Hz]: %e%s\n", freq_offset_1, vm.count("f1") ? " (--f1)" : "");
                printf("#    Frequency offset site 2 [Hz]: %e%s\n", freq_offset_2, vm.count("f2") ? " (--f2)" : "");
                printf("#    Start offset [s]: %.12e\n", start_offset);
            } else {
                uint32_t first_col = 5;
                printf("# %%ECSV 1.0\n");
                printf("# ---\n");

                int ch = vrt_stream_id_to_channel(vrt_context[0].stream_id);

                printf("# delimiter: \',\'\n");
                printf("# meta: !!omap\n");
                printf("# - vrt: !!omap\n");
                printf("#   - {stream_id: %u}\n", vrt_context[0].stream_id);
                printf("#   - {channel: %d}\n", ch);
                printf("#   - {sample_rate: %.1f}\n", (float)vrt_context[0].sample_rate);
                printf("#   - {frequency: %.1f}\n", (double)vrt_context[0].rf_freq);
                printf("#   - {frequency1: %.1f}\n", (double)vrt_context[0].rf_freq);
                printf("#   - {frequency2: %.1f}\n", (double)vrt_context[1].rf_freq);
                printf("#   - {frac_frequency1: %e}\n", (double)vrt_context[0].rf_frac_freq);
                printf("#   - {frac_frequency2: %e}\n", (double)vrt_context[1].rf_frac_freq);
                printf("#   - {bandwidth: %.1f}\n", (float)vrt_context[0].bandwidth);
                printf("#   - {rx_gain_1: %.1f}\n", (float)vrt_context[0].gain);
                printf("#   - {rx_gain_2: %.1f}\n", (float)vrt_context[1].gain);
                printf("#   - {reference_1: %s}\n", vrt_context[0].reflock == 1 ? "external" : "internal");
                printf("#   - {reference_2: %s}\n", vrt_context[1].reflock == 1 ? "external" : "internal");
                printf("#   - {time_source_1: %s}\n", vrt_context[0].time_cal == 1? "pps" : "internal");
                printf("#   - {time_source_2: %s}\n", vrt_context[1].time_cal == 1? "pps" : "internal");
                if (vrt_context[0].timestamp_calibration_time != 0)
                    printf("#   - {cal_time_1: %u}\n", vrt_context[0].timestamp_calibration_time);
                if (vrt_context[1].timestamp_calibration_time != 0)
                    printf("#   - {cal_time_2: %u}\n", vrt_context[1].timestamp_calibration_time);
                if (vrt_context[0].timestamp_adjustment != 0)
                    printf("#   - {time_adjust_1: %.9f}\n", (double)vrt_context[0].timestamp_adjustment/1e12);
                if (vrt_context[1].timestamp_adjustment != 0)
                    printf("#   - {time_adjust_2: %.9f}\n", (double)vrt_context[1].timestamp_adjustment/1e12);
                printf("# - correlation: !!omap\n");
                printf("#   - {object: %s}\n", object.c_str());
                printf("#   - {site_1: %s}\n", site1.c_str());
                printf("#   - {site_2: %s}\n", site2.c_str());
                printf("#   - {time_reference: %s}\n", "site_1");
                printf("#   - {clock_offset: %.6e}\n", clock_offset);
                printf("#   - {clock_offset_1: %.6e}\n", clock_offset_1);
                printf("#   - {clock_offset_2: %.6e}\n", clock_offset_2);
                printf("#   - {delay_correction: %.6e}\n", delay_correction);
                printf("#   - {delay_offset: %.6e}\n", cable_delay);
                printf("#   - {frequency_offset_1: %.6e}\n", freq_offset_1);
                printf("#   - {frequency_offset_2: %.6e}\n", freq_offset_2);
                printf("#   - {start_offset: %.12e}\n", start_offset);
                printf("#   - {mode: %s}\n", correlation ? "cross-correlation" : "cross-spectrum");
                printf("#   - {bins: %u}\n", num_bins);
                printf("#   - {col_first_bin: %u}\n", first_col);
                printf("#   - {bin_size: %.2f}\n", ((double)vrt_context[0].sample_rate)/((double)num_bins));
                printf("#   - {integrations: %u}\n", integrations);
                printf("#   - {integration_time: %.2f}\n", (double)integrations*(double)num_bins/(double)vrt_context[0].sample_rate);

                printf("# datatype:\n");
                printf("# - {name: timestamp, datatype: float64}\n");
                printf("# - {name: type, datatype: string}\n");
                printf("# - {name: u, unit: m, datatype: float64}\n");
                printf("# - {name: v, unit: m, datatype: float64}\n");
                printf("# - {name: w, unit: m, datatype: float64}\n");

                if (correlation) {
                    for (int32_t i = 0; i < num_bins; ++i) {
                        printf("# - {name: \'%.4e\', datatype: complex128}\n", bin_lag(i));
                    }
                } else {
                    for (int32_t i = 0; i < num_bins; ++i) {
                        printf("# - {name: \'%.0f\', datatype: complex128}\n", bin_frequency(i));
                    }
                }
                printf("# schema: astropy-2.0\n");
            }

            cable_delay += delay_correction;    
            
            // Header
            printf("timestamp, type, u, v, w");

            if (correlation) {
                for (int32_t i = 0; i < num_bins; i++) {
                        printf(", %.4e", bin_lag(i));
                }
            } else {
                for (int32_t i = 0; i < num_bins; ++i) {
                            printf(", %.0f", bin_frequency(i));
                }
            }
            printf("\n");

            current_delay = (double)vrt_context[0].sample_rate*(current_delta_range/c+cable_delay+start_offset);
            current_sample_delay = (int32_t)floor(current_delay+0.5);
            fractional_delay = current_delay - (double)current_sample_delay;

        }

        const auto time_since_last_req = now - last_req;

        if (use_fringe_stopper && vrt_packet.data && time_since_last_req > std::chrono::milliseconds(100)) {

            last_req = now;

            char message[512] = "";
            zmq_msg_t msg;
            snprintf(message, 512, "%u %llu %llu", (unsigned int)1, (long long unsigned int)vrt_packet.integer_seconds_timestamp,(long long unsigned int)vrt_packet.fractional_seconds_timestamp);
            zmq_msg_init_size(&msg, strlen(message));
            memcpy(zmq_msg_data(&msg), message, strlen(message));
            zmq_msg_send(&msg, zmq_client, ZMQ_DONTWAIT);
            zmq_msg_close(&msg);
        }

        // times refer to station 1
        if (t0 == 0 and vrt_packet.data and ch == 0) {
            uint64_t seconds = vrt_packet.integer_seconds_timestamp;
            uint64_t frac_seconds = vrt_packet.fractional_seconds_timestamp;
            t0 = (double)seconds + (double)frac_seconds/1e12;
            t_ephem = t0;
        }

        if (start_rx and vrt_packet.data) {

            if (vrt_packet.lost_frame)
               if (not continue_on_bad_packet)
                    break;

            if (int_second) {
                // packets from both channels are interleaved on one stream and
                // share a timestamp, so only track the wrap on the first channel
                if (ch != 0)
                    continue;
                // check if fractional second has wrapped
                if (vrt_packet.fractional_seconds_timestamp > last_fractional_seconds_timestamp ) {
                        last_fractional_seconds_timestamp = vrt_packet.fractional_seconds_timestamp;
                        continue;
                } else {
                    int_second = false;
                    last_update = now;
                    start_time = now;
                }
            }

            if (first_block and (ch!=0) ) {
                continue;
            } else {
                first_block = false;
            }

            {
                uint32_t space = buf_size - write_head[ch];
                if ((uint32_t)vrt_packet.num_rx_samps <= space) {
                    memcpy(&iq_samples[ch][write_head[ch]], &buffer[vrt_packet.offset],
                           vrt_packet.num_rx_samps * sizeof(std::complex<int16_t>));
                } else {
                    memcpy(&iq_samples[ch][write_head[ch]], &buffer[vrt_packet.offset],
                           space * sizeof(std::complex<int16_t>));
                    memcpy(&iq_samples[ch][0], &buffer[vrt_packet.offset + space],
                           (vrt_packet.num_rx_samps - space) * sizeof(std::complex<int16_t>));
                }
                write_head[ch] = (write_head[ch] + vrt_packet.num_rx_samps) & buf_mask;
            }

            if (ch == 0) {
                ch0_integer_seconds_timestamp    = (int64_t)vrt_packet.integer_seconds_timestamp;
                ch0_fractional_seconds_timestamp = (int64_t)vrt_packet.fractional_seconds_timestamp;
            }

            if (ch==1) {
                // both channels received (we assume they are in order)

                // The start offset is kept fixed, so the phase does not jump;
                // a change means lost or misordered packets or a re-anchored
                // timestamp in one of the streams.
                {
                    const double offset_change = packet_start_offset(vrt_packet) - start_offset;
                    if (fabs(offset_change)*(double)vrt_context[0].sample_rate > 0.5) {
                        if (start_offset_warnings++ == 0)
                            fprintf(stderr, "# Warning: the time difference between the streams changed by "
                                            "%.9f s; keeping the start offset of %.9f s\n",
                                    offset_change, start_offset);
                    }
                }

                int32_t ch0_shift = 0;
                int32_t ch1_shift = 0;
                if (current_sample_delay < 0) {
                    ch1_shift = abs(current_sample_delay);
                } else {
                    ch0_shift = abs(current_sample_delay);
                }

                uint32_t base0 = (write_head[0] - vrt_packet.num_rx_samps - ch0_shift) & buf_mask;
                uint32_t base1 = (write_head[1] - vrt_packet.num_rx_samps - ch1_shift) & buf_mask;

                for (int32_t k = 0; k < vrt_packet.num_rx_samps; k++) {

                    signal[0][signal_pointer] = std::complex<double>(
                        amplitude * (double)iq_samples[0][(base0 + k) & buf_mask].real() / 32768.0,
                        amplitude * (double)iq_samples[0][(base0 + k) & buf_mask].imag() / 32768.0
                    );

                    signal[1][signal_pointer] = std::complex<double>(
                        (double)iq_samples[1][(base1 + k) & buf_mask].real() / 32768.0,
                        (double)iq_samples[1][(base1 + k) & buf_mask].imag() / 32768.0
                    );

                    signal_pointer++;

                    if (signal_pointer == num_bins) {

                        // Sample k is the last sample of this FFT block. All times
                        // refer to station 1 and are counted from that station's
                        // packet timestamp. 
                        // ch0_shift is deliberately NOT applied here. It is how far
                        // the delay model reaches back into the ring buffer to align
                        // the two streams, not a property of the data timeline: the
                        // correlator always consumes integrations*num_bins samples
                        // per output row, so the time axis has to advance by exactly
                        // that much. Folding the model-driven shift into the time tag
                        // makes the axis non-uniform, drifting it against the
                        // integration interval as the delay changes.
                        const int64_t ps_per_second = 1000000000000LL;
                        const double  ps_per_sample = 1e12/(double)vrt_context[0].sample_rate;

                        // centre of this FFT block, epoch for the delay/fringe model
                        int64_t seconds = ch0_integer_seconds_timestamp;
                        int64_t frac_seconds = ch0_fractional_seconds_timestamp +
                            llround(((double)k - (double)num_bins/2.0)*ps_per_sample);
                        int64_t carry = frac_seconds/ps_per_second;
                        if (frac_seconds%ps_per_second < 0)
                            carry--;
                        seconds += carry;
                        frac_seconds -= carry*ps_per_second;

                        double t = (double)seconds + (double)frac_seconds/1e12;

                        // start of the integration interval, i.e. first sample of the
                        // first FFT block that goes into this accumulation: the time
                        // tag reported on the output row
                        if (integration_counter == 0) {
                            integration_start_seconds = ch0_integer_seconds_timestamp;
                            integration_start_frac_seconds = ch0_fractional_seconds_timestamp +
                                llround(((double)k + 1.0 - (double)num_bins)*ps_per_sample);
                            int64_t start_carry = integration_start_frac_seconds/ps_per_second;
                            if (integration_start_frac_seconds%ps_per_second < 0)
                                start_carry--;
                            integration_start_seconds += start_carry;
                            integration_start_frac_seconds -= start_carry*ps_per_second;
                        }

                        signal_pointer = 0;

                        fftw_execute(fft_plan[0]);
                        fftw_execute(fft_plan[1]);

                        integration_counter++;

                        clock_delay = (-clock_offset_1 * (t-t0) + clock_offset_2 * (t-t0));       

                        current_delta_range = delta_range + delta_range_dot * (t-t_ephem);
                        current_delay = current_delta_range/c + cable_delay + clock_delay + start_offset;

                        current_delay_samples = (double)vrt_context[0].sample_rate*(current_delay);
                        current_sample_delay = (int32_t)floor(current_delay_samples+0.5);
                        fractional_delay = current_delay_samples - (double)current_sample_delay;

                        // first block of this accumulation: latch the geometry so the
                        // reported u/v/w share the epoch of the reported time tag.
                        // Without this the row carries the model from the *last* block,
                        // a full integration interval after the timestamp.
                        if (integration_counter == 1) {
                            integration_start_u = range_u;
                            integration_start_v = range_v;
                            integration_start_delta_range = current_delta_range;
                        }

                        // A local oscillator that is high by f_k shifts the baseband of
                        // site k down by f_k, so the cross spectrum rotates at
                        // -(f_1 - f_2): undo that on site 1. This equals the phase rate
                        // of the clock offset term for f_k = c_k * rf_freq.
                        const double freq_phase = (freq_offset_1 - freq_offset_2)*(t - t0);

                        // The start offset only shifts the samples (see start_offset)
                        std::complex<double> phase_correction = std::exp(complexi*-2.0*pi*( (double)vrt_context[0].rf_freq*(current_delay - start_offset) - freq_phase + (double)phase_offset/360.0));

                        // correlate and integrate
                        // frac_corr is a linear phase ramp over the bin frequencies, which
                        // are in FFT order (DC first, negative frequencies from i=N/2).
                        // Split at the wrap point (i=N/2) so each half is a pure geometric
                        // sequence: no branches inside either loop, compiler can vectorize freely.
                        
                        std::complex<double> frac_corr_step = std::exp(complexi * (-2.0 * pi * fractional_delay / (double)num_bins));
                        std::complex<double> frac_corr_jump = std::exp(complexi * ( 2.0 * pi * fractional_delay));
                        std::complex<double> frac_corr = 1.0; // theta(0) = 0

                        for (int32_t i = 0; i < (int32_t)(num_bins / 2); i++) {
                            fft_result[0][i] *= phase_correction * frac_corr;
                            xcorr[i] = fft_result[0][i] * conj(fft_result[1][i]);
                            xcorr_integrated[i] += xcorr[i];
                            fft_x_integrated[i] += fft_result[0][i] * conj(fft_result[0][i]);
                            fft_y_integrated[i] += fft_result[1][i] * conj(fft_result[1][i]);
                            signal_mag[i] += std::abs(fft_result[0][i]) * std::abs(fft_result[1][i]);
                            frac_corr *= frac_corr_step;
                        }
                        frac_corr *= frac_corr_jump;
                        for (int32_t i = (int32_t)(num_bins / 2); i < (int32_t)num_bins; i++) {
                            fft_result[0][i] *= phase_correction * frac_corr;
                            xcorr[i] = fft_result[0][i] * conj(fft_result[1][i]);
                            xcorr_integrated[i] += xcorr[i];
                            fft_x_integrated[i] += fft_result[0][i] * conj(fft_result[0][i]);
                            fft_y_integrated[i] += fft_result[1][i] * conj(fft_result[1][i]);
                            signal_mag[i] += std::abs(fft_result[0][i]) * std::abs(fft_result[1][i]);
                            frac_corr *= frac_corr_step;
                        }

                        if (integration_counter == integrations) {

                            if (normalize) {
                                for (int32_t i = 0; i < num_bins; i++) {
                                    if (signal_mag[i]>0) 
                                        xcorr_integrated[i] = xcorr_integrated[i] / signal_mag[i];
                                }
                            }

                            printf("%llu.%09lli", (long long unsigned int)integration_start_seconds, (long long int)(integration_start_frac_seconds/1000));
                            printf(",%s", "xy"); // no space(s)
                            printf(", %.12e, %.12e, %.12e", integration_start_u, integration_start_v, integration_start_delta_range);

                            if (correlation) {
                                // inverse FFT
                                fftw_execute(ifft_plan);

                                for (uint32_t i = 0; i < num_bins; i++) {
                                    printf(", (%.6e%s%.6ej)", xcorr_time[i].real(), (xcorr_time[i].imag() > 0) ? "+" : "-", abs(xcorr_time[i].imag()) );
                                }
                                printf("\n");
                            } else {
                                for (uint32_t i = 0; i < num_bins; i++) {
                                    printf(", (%.6e%s%.6ej)", xcorr_integrated[i].real(), (xcorr_integrated[i].imag() > 0) ? "+" : "-", abs(xcorr_integrated[i].imag()) );
                                }
                                printf("\n");
                                if (all_hands) {
                                    printf("%llu.%09lli", (long long unsigned int)integration_start_seconds, (long long int)(integration_start_frac_seconds/1000));
                                    printf(",%s", "xx"); // no space(s)
                                    printf(", %.12e, %.12e, %.12e", integration_start_u, integration_start_v, integration_start_delta_range);
                                    for (uint32_t i = 0; i < num_bins; i++) {
                                        printf(", (%.6e%s%.6ej)", fft_x_integrated[i].real(), (fft_x_integrated[i].imag() > 0) ? "+" : "-", abs(fft_x_integrated[i].imag()) );
                                    }
                                    printf("\n");
                                    printf("%llu.%09lli", (long long unsigned int)integration_start_seconds, (long long int)(integration_start_frac_seconds/1000));
                                    printf(",%s", "yy"); // no space(s)
                                    printf(", %.12e, %.12e, %.12e", integration_start_u, integration_start_v, integration_start_delta_range);
                                    for (uint32_t i = 0; i < num_bins; i++) {
                                        printf(", (%.6e%s%.6ej)", fft_y_integrated[i].real(), (fft_y_integrated[i].imag() > 0) ? "+" : "-", abs(fft_y_integrated[i].imag()) );
                                    }
                                    printf("\n");
                                }
                            }

                            fflush(stdout);

                            integration_counter = 0;

                            for (uint32_t i = 0; i < num_bins; i++) {
                                xcorr_integrated[i] = 0;
                                fft_x_integrated[i] = 0;
                                fft_y_integrated[i] = 0;
                                signal_mag[i] = 0;
                            }
                        }
                    }
                }
            }

            // end
            num_total_samps += vrt_packet.num_rx_samps;
        }
    }

    zmq_close(zmq_client);
    zmq_close(subscriber);
    // zmq_ctx_destroy(context);

    return 0;
}
