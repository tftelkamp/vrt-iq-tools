//
// Copyright 2025 by Thomas Telkamp
//
// SPDX-License-Identifier: MIT
//

#include <unistd.h>
#include <uhd/exception.hpp>
#include <uhd/types/tune_request.hpp>
#include <uhd/usrp/multi_usrp.hpp>
#include <uhd/utils/safe_main.hpp>
#include <uhd/utils/thread.hpp>
#include <uhd/types/sensors.hpp>
#include <boost/thread.hpp>
#include <boost/format.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>
#include <chrono>
#include <complex>
#include <csignal>
#include <fstream>
#include <iostream>
#include <mutex>
#include <thread>

#include <zmq.h>
#include <assert.h>

// VRT
#include <vrt/vrt_init.h>
#include <vrt/vrt_string.h>
#include <vrt/vrt_types.h>
#include <vrt/vrt_util.h>
#include <vrt/vrt_write.h>
#include <vrt/vrt_read.h>

// VRT tools functions
#include "vrt-tools.h"

unsigned long long num_total_samps = 0;

namespace po = boost::program_options;

static bool stop_signal_called = false;
void sig_int_handler(int)
{
    stop_signal_called = true;
}

static UHD_INLINE boost::uint32_t GPIO_BIT(const size_t x)
{
    return (1 << x);
}

typedef std::function<uhd::sensor_value_t(const std::string&)> get_sensor_fn_t;

bool check_locked_sensor(std::vector<std::string> sensor_names,
    const char* sensor_name,
    get_sensor_fn_t get_sensor_fn,
    double setup_time)
{
    if (std::find(sensor_names.begin(), sensor_names.end(), sensor_name)
        == sensor_names.end())
        return false;

    auto setup_timeout = std::chrono::steady_clock::now()
                         + std::chrono::milliseconds(int64_t(setup_time * 1000));
    bool lock_detected = false;

    std::cout << boost::format("Waiting for \"%s\": ") % sensor_name;
    std::cout.flush();

    while (true) {
        if (lock_detected and (std::chrono::steady_clock::now() > setup_timeout)) {
            std::cout << " locked." << std::endl;
            break;
        }
        if (get_sensor_fn(sensor_name).to_bool()) {
            std::cout << "+";
            std::cout.flush();
            lock_detected = true;
        } else {
            if (std::chrono::steady_clock::now() > setup_timeout) {
                std::cout << std::endl;
                throw std::runtime_error(
                    str(boost::format(
                            "timed out waiting for consecutive locks on sensor \"%s\"")
                        % sensor_name));
            }
            std::cout << "_";
            std::cout.flush();
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }
    std::cout << std::endl;
    return true;
}


// A command time applies to every command that follows it, from any thread, and
// a timed command holds up the commands queued behind it. Commands that must not
// pick up the command time of the transmit thread are issued under this lock.
static std::mutex usrp_cmd_mutex;

static std::string format_time(const uhd::time_spec_t& t)
{
    return str(boost::format("%d.%06d") % t.get_full_secs()
               % (int64_t)std::floor(t.get_frac_secs() * 1e6));
}

void transmit_worker(uhd::usrp::multi_usrp::sptr usrp,
                     uhd::tx_streamer::sptr tx_streamer,
                     void *zmq_transmit,
                     double tx_freq,
                     double tx_lo_offset,
                     double tx_gain,
                     bool enable_gpio,
                     double gpio_delay,
                     std::vector<size_t> tx_channel_nums,
                     size_t active_tx_chan,
                     size_t active_tx_index,
                     bool priority)
   {

    // the transmit stream should not be interrupted by the receive thread
    if (priority)
        uhd::set_thread_priority_safe();

    // the rate the device actually transmits at, which sets the burst duration
    const double sample_rate = usrp->get_tx_rate(active_tx_chan);

    std::vector<std::complex<short>> buff(VRT_SAMPLES_PER_PACKET);
    // the AD9361 needs as many TX as RX channels, unused channels transmit zeros
    std::vector<std::complex<short>> zero_buff(VRT_SAMPLES_PER_PACKET, std::complex<short>(0, 0));
    std::vector<std::complex<short>*> buffs(tx_channel_nums.size(), &zero_buff.front());
    buffs[active_tx_index] = &buff.front();
    // all channels zero, to fill the samples of lost packets
    const std::vector<std::complex<short>*> zero_buffs(tx_channel_nums.size(), &zero_buff.front());
    // pointers into the remainder of a partial send
    std::vector<std::complex<short>*> send_buffs(buffs);

    uint32_t tx_zmq_buffer[VRT_DATA_PACKET_SIZE];

    uhd::tx_metadata_t metadata;
    metadata.start_of_burst = false;
    metadata.end_of_burst   = false;
    metadata.has_time_spec  = false;

    std::string gpio = "FP0";

    //configure GPIO
    uint32_t gpio_bit = 0;
    uint32_t duplex_bit = 1;
    size_t num_bits = 6;
    boost::uint32_t mask = (1 << num_bits) - 1;

    const uhd::time_spec_t gpio_advance(enable_gpio ? gpio_delay / 1000.0 : 0.0);

    // time for the first samples of an untimed burst to reach the device
    const uhd::time_spec_t start_margin(0.05);

    // gaps up to this long are filled with zeros, longer jumps restart the timeline
    const int64_t max_gap_ps = VRT_PS_PER_SECOND;

    if (enable_gpio) {
        std::lock_guard<std::mutex> lock(usrp_cmd_mutex);

        //set data direction register (DDR)
        usrp->set_gpio_attr(gpio, "DDR", (GPIO_BIT(gpio_bit)|GPIO_BIT(duplex_bit)), mask);

        //set control register
        usrp->set_gpio_attr(gpio, "CTRL", GPIO_BIT(duplex_bit), mask);

        //set output values
        usrp->set_gpio_attr(gpio, "OUT", 0, mask);

        // ATR Duplex for testing on GPIO duplex_bit
        usrp->set_gpio_attr(gpio, "ATR_XX", GPIO_BIT(duplex_bit), mask);
    }

    // Switch the GPIO at the given device time, the command time is cleared again
    // so later commands are not timed
    auto set_gpio_at = [&](bool on, const uhd::time_spec_t& at) {
        std::lock_guard<std::mutex> lock(usrp_cmd_mutex);
        usrp->set_command_time(at);
        usrp->set_gpio_attr(gpio, "OUT", on ? GPIO_BIT(gpio_bit) : 0, GPIO_BIT(gpio_bit));
        usrp->clear_command_time();
    };

    // Burst state. The burst timeline follows the stream timestamps: the samples
    // at stream time ref_ts + n transmit at burst_start + n, lost packets are
    // filled with zeros to keep it that way.
    bool in_burst = false;
    bool drop_reported = false;
    uhd::time_spec_t burst_start;
    struct vrt_time_ps ref_ts = {0, 0};
    uint64_t ref_samples = 0;
    uint64_t burst_samples = 0;     // handed to the device, zero fill included
    uint64_t fill_samples = 0;
    uint64_t dropped_packets = 0;
    // the rate of the stream timestamps, from the start of transmission context
    double stream_rate = sample_rate;

    // async events, reported when the device acknowledges the end of the burst
    uint64_t underflows = 0, late = 0, seq_errors = 0;

    // Send all samples. A timeout only means the device has no room yet, for
    // instance while it waits for the start time, so the send is retried.
    auto send_all = [&](const std::vector<std::complex<short>*>& b, size_t n) {
        size_t sent = 0;
        while (sent < n and not stop_signal_called) {
            for (size_t i = 0; i < b.size(); i++) {
                send_buffs[i] = b[i] + sent;
            }
            const size_t num_tx_samps = tx_streamer->send(send_buffs, n - sent, metadata, 1.0);
            if (num_tx_samps > 0) {
                metadata.start_of_burst = false;
                metadata.has_time_spec  = false;
            }
            sent += num_tx_samps;
        }
        burst_samples += sent;
    };

    auto send_zeros = [&](uint64_t n) {
        while (n > 0 and not stop_signal_called) {
            const size_t chunk = std::min<uint64_t>(n, VRT_SAMPLES_PER_PACKET);
            send_all(zero_buffs, chunk);
            n -= chunk;
        }
    };

    // Compare a stream timestamp with the burst timeline. Fills a gap with zeros
    // and returns true when the samples at ts continue the burst, false when they
    // lie before what was sent already.
    auto align_to = [&](const struct vrt_time_ps& ts) {
        const struct vrt_time_ps expected =
            vrt_time_add_samples(ref_ts, burst_samples - ref_samples, stream_rate);
        const int64_t diff_ps = vrt_time_diff_ps(ts, expected);
        const int64_t gap = std::llround((double)diff_ps * 1e-12 * stream_rate);

        if (diff_ps >= max_gap_ps or diff_ps <= -max_gap_ps) {
            printf("Warning: timestamp jump of %.3f s, restarting the burst timeline.\n",
                   (double)diff_ps * 1e-12);
            ref_ts = ts;
            ref_samples = burst_samples;
            return true;
        }
        if (gap > 0) {
            printf("Warning: %lld samples lost, filled with zeros.\n", (long long)gap);
            send_zeros(gap);
            fill_samples += gap;
        } else if (gap < 0) {
            printf("Warning: packet %lld samples before the burst timeline, dropped.\n",
                   (long long)-gap);
            return false;
        }
        return true;
    };

    auto end_burst = [&]() {
        if (burst_samples > 0) {
            metadata.start_of_burst = false;
            metadata.end_of_burst   = true;
            metadata.has_time_spec  = false;
            tx_streamer->send(zero_buffs, 0, metadata);
            metadata.end_of_burst   = false;
        }

        const uhd::time_spec_t stop_time =
            burst_start + uhd::time_spec_t::from_ticks((long long)burst_samples, sample_rate);

        if (enable_gpio) {
            set_gpio_at(false, stop_time + gpio_advance);
        }

        printf("End transmit: %llu samples (%llu zero filled), stop at %s",
               (unsigned long long)burst_samples, (unsigned long long)fill_samples,
               format_time(stop_time).c_str());
        if (enable_gpio)
            printf(", GPIO off at %s", format_time(stop_time + gpio_advance).c_str());
        printf(".\n");

        in_burst = false;
    };

    // send data until the signal handler gets called
    while (not stop_signal_called) {

        // Device events of the transmission
        uhd::async_metadata_t async_md;
        while (tx_streamer->recv_async_msg(async_md, 0.0)) {
            switch (async_md.event_code) {
                case uhd::async_metadata_t::EVENT_CODE_BURST_ACK:
                    if (late) {
                        printf("Warning: burst started late, the device dropped its samples.\n");
                    }
                    if (underflows or seq_errors) {
                        printf("Warning: burst had %llu underflows and %llu sequence errors, "
                               "it no longer matches its timestamps and the GPIO.\n",
                               (unsigned long long)underflows, (unsigned long long)seq_errors);
                    }
                    if (not (late or underflows or seq_errors)) {
                        printf("Burst acknowledged, no errors.\n");
                    }
                    break;
                case uhd::async_metadata_t::EVENT_CODE_UNDERFLOW:
                case uhd::async_metadata_t::EVENT_CODE_UNDERFLOW_IN_PACKET:
                    underflows++;
                    break;
                case uhd::async_metadata_t::EVENT_CODE_TIME_ERROR:
                    late++;
                    break;
                case uhd::async_metadata_t::EVENT_CODE_SEQ_ERROR:
                case uhd::async_metadata_t::EVENT_CODE_SEQ_ERROR_IN_BURST:
                    seq_errors++;
                    break;
                default:
                    break;
            }
        }

        // Receive data, times out so the stop signal is seen
        int len = zmq_recv(zmq_transmit, tx_zmq_buffer, sizeof(tx_zmq_buffer), 0);

        if (len < 0)
            continue;

        if (len > (int)sizeof(tx_zmq_buffer) or len % 4 != 0) {
            fprintf(stderr, "Dropping transmit message of %i bytes.\n", len);
            continue;
        }

        struct vrt_header h;
        struct vrt_fields f;

        int32_t offset = 0;
        int32_t size = len / 4;
        int32_t rv = vrt_read_header(tx_zmq_buffer + offset, size - offset, &h, true);

        /* Parse header */
        if (rv < 0) {
            fprintf(stderr, "Failed to parse header: %s\n", vrt_string_error(rv));
            continue;
        }
        offset += rv;

        if (h.packet_size > size) {
            fprintf(stderr, "Dropping truncated transmit packet.\n");
            continue;
        }

        /* Parse fields */
        rv = vrt_read_fields(&h, tx_zmq_buffer + offset, size - offset, &f, true);
        if (rv < 0) {
            fprintf(stderr, "Failed to parse fields section: %s\n", vrt_string_error(rv));
            continue;
        }
        offset += rv;

        const struct vrt_time_ps packet_ts = {(int64_t)f.integer_seconds_timestamp,
                                              f.fractional_seconds_timestamp};

        if (h.packet_type == VRT_PT_IF_DATA_WITH_STREAM_ID) {

            if (not in_burst) {
                if (not drop_reported) {
                    printf("Dropping data until the start of a transmission.\n");
                    drop_reported = true;
                }
                dropped_packets++;
                continue;
            }

            const uint32_t num_rx_samps = h.packet_size - offset - (h.has.trailer ? 1 : 0);

            if (num_rx_samps > VRT_SAMPLES_PER_PACKET)
                continue;

            if (not align_to(packet_ts))
                continue;

            // the samples are 16 bit I/Q pairs in host order, as the device takes them
            memcpy(buff.data(), &tx_zmq_buffer[offset], num_rx_samps * sizeof(uint32_t));

            send_all(buffs, num_rx_samps);

        } else if (h.packet_type == VRT_PT_IF_CONTEXT) {
            // Context

            struct vrt_if_context c;
            rv = vrt_read_if_context(tx_zmq_buffer + offset, size - offset, &c, true);
            if (rv < 0) {
                fprintf(stderr, "Failed to parse IF context section: %s\n", vrt_string_error(rv));
                continue;
            }

            if (c.context_field_change_indicator) {
                std::lock_guard<std::mutex> lock(usrp_cmd_mutex);

                double lo_offset;
                if (c.has.if_band_offset) {
                    lo_offset = c.if_band_offset;
                } else {
                    lo_offset = tx_lo_offset;
                }

                if (c.has.rf_reference_frequency) {
                    if (tx_freq != (double)round(c.rf_reference_frequency)) {
                        tx_freq = (double)round(c.rf_reference_frequency);
                        std::cout << boost::format("    Setting TX Freq: %f MHz...") % (tx_freq / 1e6)
                                  << std::endl;
                        std::cout << boost::format("    Setting TX LO Offset: %f MHz...") % (lo_offset / 1e6)
                                  << std::endl;
                        uhd::tune_request_t tune_request(tx_freq, lo_offset);
                        // if (vm.count("int-n"))
                        //     tune_request.args = uhd::device_addr_t("mode_n=integer");
                        for (size_t ch = 0; ch < tx_channel_nums.size(); ch++) {
                            usrp->set_tx_freq(tune_request, tx_channel_nums[ch]);
                        }
                        std::cout << boost::format("    Actual TX Freq: %f MHz...")
                                         % (usrp->get_tx_freq(active_tx_chan) / 1e6)
                                  << std::endl;
                    }
                }
                if (c.has.gain) {
                    if (tx_gain != c.gain.stage1) {
                        tx_gain = c.gain.stage1;
                        std::cout << boost::format("    Setting TX Gain: %f dB...") % tx_gain << std::endl;
                        usrp->set_tx_gain(tx_gain, active_tx_chan);
                        std::cout << boost::format("    Actual TX Gain: %f dB...")
                                         % usrp->get_tx_gain(active_tx_chan)
                                  << std::endl;
                    }
                }
            }

            if (c.state_and_event_indicators.user_defined == 0x1) {

                // a start without an end, finish the previous burst first
                if (in_burst) {
                    printf("Warning: start of transmission without end of the previous one.\n");
                    end_burst();
                }

                if (c.has.sample_rate and std::fabs(c.sample_rate - sample_rate) > 0.5) {
                    printf("Warning: stream sample rate %f differs from the TX rate %f.\n",
                           c.sample_rate, sample_rate);
                }

                uhd::time_spec_t now;
                {
                    std::lock_guard<std::mutex> lock(usrp_cmd_mutex);
                    now = usrp->get_time_now();
                }

                const bool timed = c.state_and_event_indicators.has.calibrated_time
                                   and c.state_and_event_indicators.calibrated_time;

                if (timed) {
                    burst_start = uhd::time_spec_t((int64_t)packet_ts.seconds,
                                                   (double)packet_ts.frac_ps / 1e12);
                    if (burst_start - gpio_advance < now) {
                        printf("Warning: start time %s is too close, device time is %s.\n",
                               format_time(burst_start).c_str(), format_time(now).c_str());
                    }
                } else {
                    // untimed, start as soon as the GPIO is ready
                    burst_start = now + gpio_advance + start_margin;
                }

                if (enable_gpio) {
                    set_gpio_at(true, burst_start - gpio_advance);
                }

                metadata.start_of_burst = true;
                metadata.end_of_burst   = false;
                metadata.has_time_spec  = true;
                metadata.time_spec      = burst_start;

                in_burst = true;
                drop_reported = false;
                stream_rate = (c.has.sample_rate and c.sample_rate > 0) ? c.sample_rate : sample_rate;
                ref_ts = packet_ts;
                ref_samples = 0;
                burst_samples = 0;
                fill_samples = 0;
                underflows = late = seq_errors = 0;

                printf("%s transmit at %s (device time %s)",
                       timed ? "Timed" : "Untimed", format_time(burst_start).c_str(),
                       format_time(now).c_str());
                if (enable_gpio)
                    printf(", GPIO on at %s", format_time(burst_start - gpio_advance).c_str());
                printf(".\n");

                if (dropped_packets > 0) {
                    printf("Dropped %llu packets before the start of the transmission.\n",
                           (unsigned long long)dropped_packets);
                    dropped_packets = 0;
                }

            } else if (c.state_and_event_indicators.user_defined == 0x2) {

                if (in_burst) {
                    // the end is timestamped with the end of the last sample, packets
                    // lost just before it are filled as well
                    align_to(packet_ts);
                    end_burst();
                }
            }
        }
    }

    // Stopped, end a burst in progress and leave the GPIO off
    if (in_burst) {
        printf("Stopped during a transmission.\n");
        end_burst();
    }

    if (enable_gpio) {
        std::lock_guard<std::mutex> lock(usrp_cmd_mutex);
        usrp->clear_command_time();
        usrp->set_gpio_attr(gpio, "OUT", 0, GPIO_BIT(gpio_bit));
    }
}


void cw_transmit_worker(uhd::tx_streamer::sptr tx_streamer,
                        double cw_amplitude,
                        double cw_tone,
                        double sample_rate,
                        std::vector<size_t> tx_channel_nums,
                        size_t active_tx_index,
                        bool priority)
   {

    // a continuous stream should not be interrupted by the receive thread
    if (priority)
        uhd::set_thread_priority_safe();

    std::vector<std::complex<short>> buff(VRT_SAMPLES_PER_PACKET);
    // the AD9361 needs as many TX as RX channels, unused channels transmit zeros
    std::vector<std::complex<short>> zero_buff(VRT_SAMPLES_PER_PACKET, std::complex<short>(0, 0));
    std::vector<std::complex<short>*> buffs(tx_channel_nums.size(), &zero_buff.front());
    buffs[active_tx_index] = &buff.front();
    // pointers into the remainder of a partial send
    std::vector<std::complex<short>*> send_buffs(buffs);

    const size_t samps_per_buff = VRT_SAMPLES_PER_PACKET; // spb
    const double scale = cw_amplitude * 32767.0;

    // Phase increment per sample, and the phasor that rotates the tone by that
    // increment. Rotating is much cheaper than a sin/cos per sample, which at higher
    // sample rates does not leave enough time to keep the transmit buffer filled.
    const double phase_increment = 2.0 * M_PI * cw_tone / sample_rate;
    const std::complex<double> rotation(cos(phase_increment), sin(phase_increment));
    double phase = 0;

    // If the tone completes a whole number of cycles in a buffer, that buffer can be
    // filled once and sent forever. A zero tone (carrier at the LO) is that same case.
    const double cycles_per_buff = (double)samps_per_buff * cw_tone / sample_rate;
    const bool tone_periodic = fabs(cycles_per_buff - round(cycles_per_buff)) < 1e-9;

    // fill the buffer with the tone, continuing the phase of the previous buffer
    auto fill_buffer = [&]() {
        std::complex<double> phasor(cos(phase), sin(phase));
        for (size_t i = 0; i < samps_per_buff; i++) {
            buff[i] = std::complex<short>((short)round(scale * phasor.real()),
                                          (short)round(scale * phasor.imag()));
            phasor *= rotation;
        }
        // the accumulated phase is kept exact, the rotated phasor is not
        phase = fmod(phase + phase_increment * (double)samps_per_buff, 2.0 * M_PI);
    };

    fill_buffer();

    uhd::tx_metadata_t metadata;
    metadata.start_of_burst = true;
    metadata.end_of_burst   = false;
    metadata.has_time_spec  = false;

    // send data until the signal handler gets called
    while (not stop_signal_called) {

        if (not tone_periodic)
            fill_buffer();

        // send blocks until there is room in the device buffer, which paces this loop
        size_t num_tx_samps = tx_streamer->send(buffs, samps_per_buff, metadata, 1.0);

        metadata.start_of_burst = false;

        // A send that timed out has to be finished, dropping the remainder would
        // leave a gap in the stream and underflow the device.
        while (num_tx_samps < samps_per_buff and not stop_signal_called) {
            fprintf(stderr, "Timeout on transmit: %lu of %lu samples sent.\n",
                    (unsigned long)num_tx_samps, (unsigned long)samps_per_buff);
            for (size_t i = 0; i < buffs.size(); i++) {
                send_buffs[i] = buffs[i] + num_tx_samps;
            }
            num_tx_samps += tx_streamer->send(send_buffs, samps_per_buff - num_tx_samps,
                                              metadata, 1.0);
        }
    }

    // send a mini EOB packet
    metadata.end_of_burst = true;
    metadata.start_of_burst = false;
    metadata.has_time_spec  = false;
    tx_streamer->send(buffs, 0, metadata);
}


int UHD_SAFE_MAIN(int argc, char* argv[])
{
    // variables to be set by po
    std::string file, type, ant_list, subdev, tx_subdev, tx_ant, ref, channel_list, gain_list, freq_list, merge_address_list, merge_port_list;
    std::string mixer_sideband;
    size_t total_num_samps, spb;
    uint16_t instance, port;
    uint16_t tx_gain;
    size_t active_tx_chan;
    size_t mixer_rx_channel = 0;
    int hwm, io_threads;
    uint32_t stream_id;
    double rate, freq, bw, tx_bw, total_time, setup_time, lo_offset, tx_freq, tx_lo_offset, if_freq, pps_offset, gpio_delay, master_clock_rate;
    double cw_amplitude, cw_tone;
    double mixer_freq, mixer_rf = 0;
    uint32_t timestamp_calibration_time = 0;
    std::string actual_clock_source, actual_time_source;

    bool context_changed = true;
    bool merge;

    // recv_frame_size=1024, num_recv_frames=1024, recv_buff_size
    std::string stdargs = "num_recv_frames=1024";
    std::string args;

    // setup the program options
    po::options_description desc("Allowed options");
    // clang-format off
    desc.add_options()
        ("help,h", "help message")
        ("args", po::value<std::string>(&args)->default_value(""), "multi uhd device address args")
        // ("type", po::value<std::string>(&type)->default_value("short"), "sample type: double, float, or short")
        ("nsamps", po::value<size_t>(&total_num_samps)->default_value(0), "total number of samples to receive")
        ("duration", po::value<double>(&total_time)->default_value(0), "total number of seconds to receive")
        // ("spb", po::value<size_t>(&spb)->default_value(10000), "samples per buffer")
        ("rate", po::value<double>(&rate)->default_value(1e6), "rate of incoming samples")
        ("master-clock-rate", po::value<double>(&master_clock_rate), "master clock rate")
        ("freq", po::value<std::string>(&freq_list)->required(), "RF center frequency (list) in Hz")
        ("if-freq", po::value<double>(&if_freq)->default_value(0.0), "IF center frequency in Hz")
        ("lo-offset", po::value<double>(&lo_offset)->default_value(0.0),
            "Offset for frontend LO in Hz (optional)")
        ("gain", po::value<std::string>(&gain_list), "gain(s) for the RF chain")
        ("ant", po::value<std::string>(&ant_list), "antenna selection")
        ("subdev", po::value<std::string>(&subdev), "subdevice specification")
        ("usrp-channel", po::value<std::string>(&channel_list)->default_value("0"), "which usrp channel(s) to use (specify \"0\", \"1\", \"0,1\", etc)")
        ("zmq-split", "create a ZeroMQ stream per VRT channel, increasing port number for additional streams")
        ("bw", po::value<double>(&bw), "analog frontend filter bandwidth in Hz")
        ("ref", po::value<std::string>(&ref), "reference source (internal, external, mimo, gpsdo)")
        ("tx", "enable tx (VRT stream in over ZMQ)")
        ("cw", "enable tx of a continuous wave, without VRT stream in")
        ("cw-amplitude", po::value<double>(&cw_amplitude)->default_value(1.0), "CW amplitude, relative to full scale (0-1)")
        ("cw-tone", po::value<double>(&cw_tone)->default_value(0.0), "CW tone offset from the TX center frequency in Hz")
        ("mixer-freq", po::value<double>(&mixer_freq),
            "use the CW as LO for an external mixer, at the given RF frequency in Hz. Implies --cw. "
            "The mixer is on the TX/RX pair selected with --tx-channel, where the RX frequency "
            "(--freq) is the IF and the LO is calculated from it. Other channels receive normally")
        ("mixer-sideband", po::value<std::string>(&mixer_sideband)->default_value("usb"),
            "sideband of the external mixer: usb (LO = |RF-IF|, not inverted) or "
            "lsb (LO = RF+IF, inverted spectrum)")
        ("mixer-deinvert", "de-invert the spectrum of the mixer channel by conjugating the "
            "samples, so that an lsb mixer results in a non-inverted VRT stream")
        ("tx-freq", po::value<double>(&tx_freq)->default_value(0.0), "TX RF center frequency in Hz")
        ("tx-lo-offset", po::value<double>(&tx_lo_offset)->default_value(0.0),
            "Offset for TX frontend LO in Hz (optional)")
        ("tx-gain", po::value<uint16_t>(&tx_gain)->default_value(0), "gain for the TX RF chain")
        ("tx-bw", po::value<double>(&tx_bw), "TX analog frontend filter bandwidth in Hz")
        ("tx-channel", po::value<size_t>(&active_tx_chan)->default_value(0), "which usrp channel to transmit on (specify \"0\" or \"1\"), other TX channels are muted")
        ("tx-subdev", po::value<std::string>(&tx_subdev), "TX subdevice specification")
        ("tx-ant", po::value<std::string>(&tx_ant), "TX antenna selection")
        ("gpio", "enable GPIO (TX)")
        ("gpio-delay", po::value<double>(&gpio_delay)->default_value(50), "GPIO advance/delay (ms)")
        ("setup", po::value<double>(&setup_time)->default_value(1.0), "seconds of setup time")
        ("progress", "periodically display short-term bandwidth")
        ("stats", "show average bandwidth on exit")
        ("pps", "use external pps signal")
        ("pps-offset", po::value<double>(&pps_offset)->default_value(0), "Offset of the PPS pulse in sec.")
        ("temp", "read temperature sensor")
        ("int-second", "align start of reception to integer second")
        ("null", "run without streaming")
        ("priority", "enable realtime scheduling")
        ("continue", "don't abort on a bad packet")
        ("skip-lo", "skip checking LO lock status")
        ("no-dc-offset", "disable automatic RX DC offset correction")
        ("int-n", "tune USRP with integer-N tuning")
        ("port", po::value<uint16_t>(&port), "VRT ZMQ port")
        ("instance", po::value<uint16_t>(&instance)->default_value(0), "VRT ZMQ instance")
        ("merge", po::value<bool>(&merge)->default_value(true), "Merge another VRT ZMQ stream (SUB connect)")
        ("merge-port", po::value<std::string>(&merge_port_list)->default_value("50011"), "VRT ZMQ merge port")
        ("merge-address", po::value<std::string>(&merge_address_list)->default_value("localhost"), "VRT ZMQ merge address")
        ("io-threads", po::value<int>(&io_threads)->default_value(1), "ZMQ IO threads")
        ("hwm", po::value<int>(&hwm)->default_value(10000), "VRT ZMQ HWM")
    ;
    // clang-format on
    po::variables_map vm;
    auto parsed = po::command_line_parser(argc, argv).options(desc).positional({}).run();
    po::store(parsed, vm);

    // print the help message
    if (vm.count("help") || argc < 2) {
        std::cout << boost::format("UHD samples to VRT. %s") % desc << std::endl;
        std::cout << std::endl
                  << "This application streams data from a USRP "
                     "device to VRT.\n"
                  << std::endl;
        return ~0;
    }
    po::notify(vm);

    bool bw_summary             = vm.count("progress") > 0;
    bool stats                  = vm.count("stats") > 0;
    bool null                   = vm.count("null") > 0;
    bool continue_on_bad_packet = vm.count("continue") > 0;
    bool enable_temp            = vm.count("temp") > 0;
    bool enable_mixer           = vm.count("mixer-freq") > 0;
    bool enable_cw              = vm.count("cw") > 0 or enable_mixer;
    bool enable_tx              = vm.count("tx") > 0 or enable_cw;
    bool enable_gpio            = vm.count("gpio") > 0;
    bool split                  = vm.count("zmq-split") > 0;
    bool set_master_clock       = vm.count("master-clock-rate") > 0;
    bool priority               = vm.count("priority") > 0;
    bool deinvert_mixer         = vm.count("mixer-deinvert") > 0;
    bool mixer_lsb              = false;
    bool mixer_sum              = false;

    if (enable_cw and vm.count("tx") > 0) {
        std::cerr << "Please specify either --tx or --cw, not both" << std::endl;
        return ~0;
    }

    if (enable_cw and (cw_amplitude <= 0 or cw_amplitude > 1.0)) {
        std::cerr << "CW amplitude should be in the range (0,1]" << std::endl;
        return ~0;
    }

    if (enable_mixer) {
        boost::to_lower(mixer_sideband);
        if (mixer_sideband == "lsb") {
            mixer_lsb = true;
        } else if (mixer_sideband != "usb") {
            std::cerr << "Mixer sideband should be either usb or lsb" << std::endl;
            return ~0;
        }

        // --if-freq describes a fixed external downconverter and would be counted twice
        if (if_freq != 0.0) {
            std::cerr << "--if-freq cannot be combined with --mixer-freq" << std::endl;
            return ~0;
        }

        if (not vm["tx-freq"].defaulted()) {
            std::cout << "Warning: --tx-freq is ignored in mixer mode, "
                         "the LO is calculated from --mixer-freq and --freq." << std::endl;
        }

        // the LO leakage of an offset TX LO would act as a second LO for the mixer
        if (tx_lo_offset != 0.0) {
            std::cout << "Warning: a TX LO offset gives the external mixer a second LO "
                         "at the leakage frequency." << std::endl;
        }

        if (cw_tone != 0.0) {
            std::cout << "Warning: a CW tone offset gives the external mixer a second LO "
                         "at the TX LO leakage frequency." << std::endl;
        }

        if (deinvert_mixer and not mixer_lsb) {
            std::cout << "Warning: --mixer-deinvert only applies to an lsb mixer, ignoring."
                      << std::endl;
        }
    }

    if (deinvert_mixer and not enable_mixer) {
        std::cout << "Warning: --mixer-deinvert requires --mixer-freq, ignoring." << std::endl;
    }

    // a transmit buffer is only needed when transmitting
    if (enable_tx)
        stdargs += ",num_send_frames=1024";

    if (enable_cw and enable_gpio) {
        std::cout << "Warning: GPIO is not supported in CW mode, ignoring --gpio." << std::endl;
        enable_gpio = false;
    }

    struct vrt_packet p;
    vrt_init_packet(&p);

    /* Warn if not standards compliant */
    if (vrt_is_platform_little_endian()) {
        printf("Warning: little endian support is work in progress.\n");
    }

    /* VRT init */
    vrt_init_data_packet(&p);

    p.fields.stream_id = 0;

    // detect channels to use
    std::vector<std::string> channel_strings;
    std::vector<size_t> channel_nums;
    boost::split(channel_strings, channel_list, boost::is_any_of("\"',"));

    // ZMQ
    void *zmq_server[MAX_CHANNELS];
    void *zmq_control;
    void *zmq_transmit = nullptr;

    void *context = zmq_ctx_new();
    void *responder;
    int rc;

    zmq_ctx_set (context, ZMQ_IO_THREADS, io_threads);

    // Checked explicitly: assert() is compiled out in release builds (NDEBUG),
    // so a failed bind (e.g. port already in use) would go unnoticed.
    auto zmq_fail = [](const char* what, const std::string& endpoint) {
        fprintf(stderr, "Error: unable to %s %s: %s\n", what, endpoint.c_str(), zmq_strerror(errno));
        return ~0;
    };

    uint16_t main_port;

    if (vm.count("port") > 0) {
        main_port = port;
    } else {
        main_port = DEFAULT_MAIN_PORT + MAX_CHANNELS*instance;
    }

    if (split) {
        for (size_t ch = 0; ch < channel_strings.size(); ch++) {
            responder = zmq_socket(context, ZMQ_PUB);
            rc = zmq_setsockopt (responder, ZMQ_SNDHWM, &hwm, sizeof hwm);
            assert(rc == 0);
            std::string connect_string = "tcp://*:" + std::to_string(main_port+ch);
            if (zmq_bind(responder, connect_string.c_str()) != 0)
                return zmq_fail("bind", connect_string);
            zmq_server[ch] = responder;
        }
    } else {
        responder = zmq_socket(context, ZMQ_PUB);
        rc = zmq_setsockopt (responder, ZMQ_SNDHWM, &hwm, sizeof hwm);
        assert(rc == 0);
        std::string connect_string = "tcp://*:" + std::to_string(main_port);
        if (zmq_bind(responder, connect_string.c_str()) != 0)
            return zmq_fail("bind", connect_string);
        zmq_server[0] = responder;
    }

    responder = zmq_socket(context, ZMQ_SUB);
    std::string control_string = "tcp://*:" + std::to_string(main_port+200);
    if (zmq_bind(responder, control_string.c_str()) != 0)
        return zmq_fail("bind", control_string);
    zmq_control = responder;
    zmq_setsockopt(zmq_control, ZMQ_SUBSCRIBE, "", 0);

    if (enable_tx and not enable_cw) {
        responder = zmq_socket(context, ZMQ_SUB);
        // room for the lead the transmit stream runs ahead
        rc = zmq_setsockopt (responder, ZMQ_RCVHWM, &hwm, sizeof hwm);
        assert(rc == 0);
        // a blocking receive that still sees the stop signal
        int rcvtimeo = 100;
        rc = zmq_setsockopt (responder, ZMQ_RCVTIMEO, &rcvtimeo, sizeof rcvtimeo);
        assert(rc == 0);
        std::string tx_string = "tcp://*:" + std::to_string(main_port+400);
        if (zmq_bind(responder, tx_string.c_str()) != 0)
            return zmq_fail("bind", tx_string);
        zmq_transmit = responder;
        zmq_setsockopt(zmq_transmit, ZMQ_SUBSCRIBE, "", 0);
    }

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
            if (zmq_connect(merge_zmq[i], connect_string.c_str()) != 0)
                return zmq_fail("connect to", connect_string);
            zmq_setsockopt(merge_zmq[i], ZMQ_SUBSCRIBE, "", 0);
        }
    }

    // create a usrp device

    if (not vm["args"].defaulted()) {
        args = stdargs + "," + args;
    } else
        args = stdargs;

    if (set_master_clock) {
        args = args + ",master_clock_rate=" + std::to_string((uint32_t)master_clock_rate);
    }

    std::cout << std::endl;
    std::cout << boost::format("Creating the usrp device with: %s...") % args
              << std::endl;
    uhd::usrp::multi_usrp::sptr usrp = uhd::usrp::multi_usrp::make(args);

    // Lock mboard clocks
    if (vm.count("ref")) {
        usrp->set_clock_source(ref);
        if (ref == "gpsdo") {
            usrp->set_time_source(ref);
        }
    }

    if (vm.count("pps")) {
        usrp->set_time_source("external");
    }

    actual_clock_source = usrp->get_clock_source(0);
    actual_time_source = usrp->get_time_source(0);
    std::cout << "Clock source is " << actual_clock_source << std::endl;
    std::cout << "Time source is " << actual_time_source << std::endl;

    // always select the subdevice first, the channel mapping affects the other settings
    if (vm.count("subdev"))
        usrp->set_rx_subdev_spec(subdev);

    if (vm.count("tx-subdev"))
        usrp->set_tx_subdev_spec(tx_subdev);

    std::cout << boost::format("Using Device: %s") % usrp->get_pp_string() << std::endl;

    // detect which channels to use
    for (size_t ch = 0; ch < channel_strings.size(); ch++) {
        size_t chan = std::stoi(channel_strings[ch]);
        if (chan >= usrp->get_rx_num_channels()) {
            throw std::runtime_error("Invalid channel(s) specified.");
        } else
            channel_nums.push_back(std::stoi(channel_strings[ch]));
    }

    // the AD9361 does not support 1TX2RX, so transmit on as many channels as
    // are received on. Only one channel carries the signal, the others are muted.
    std::vector<size_t> tx_channel_nums;
    size_t active_tx_index = 0;  // position of the transmitting channel in tx_channel_nums
    if (enable_tx) {
        if (channel_nums.size() > usrp->get_tx_num_channels()) {
            throw std::runtime_error("Not enough TX channels available for the number of RX "
                                     "channels used. Specify a TX subdevice with --tx-subdev.");
        }
        if (active_tx_chan >= usrp->get_tx_num_channels()) {
            throw std::runtime_error("Invalid TX channel specified.");
        }
        if (channel_nums.size() == 1) {
            // a single channel can be transmitted on any of the TX channels
            tx_channel_nums.push_back(active_tx_chan);
        } else {
            // more than one channel has to start at TX channel 0, one of them transmits
            if (active_tx_chan >= channel_nums.size()) {
                throw std::runtime_error("TX channel " + std::to_string(active_tx_chan) +
                                         " is not available when receiving on " +
                                         std::to_string(channel_nums.size()) + " channels.");
            }
            for (size_t ch = 0; ch < channel_nums.size(); ch++) {
                tx_channel_nums.push_back(ch);
            }
            active_tx_index = active_tx_chan;
        }
        // the external mixer is fed by the TX of the transmitting channel, and its
        // output goes into the RX of that same channel
        mixer_rx_channel = channel_nums[active_tx_index];
    }

    // create a receive streamer
    const std::string& cpu_format = "sc16";
    const std::string& wire_format = "sc16";
    uhd::stream_args_t stream_args(cpu_format, wire_format);
    stream_args.channels             = channel_nums;
    uhd::rx_streamer::sptr rx_stream = usrp->get_rx_stream(stream_args);

    // set the sample rate
    if (rate <= 0.0) {
        std::cerr << "Please specify a valid sample rate" << std::endl;
        return ~0;
    }
    std::cout << boost::format("Setting RX Rate: %f Msps...") % (rate / 1e6) << std::endl;
    usrp->set_rx_rate(rate);
    std::cout << boost::format("Actual RX Rate: %.9f sps...")
                     % (usrp->get_rx_rate())
              << std::endl
              << std::endl;

    if (enable_tx) {
        std::cout << boost::format("Setting TX Rate: %f Msps...") % (rate / 1e6) << std::endl;
        usrp->set_tx_rate(rate);
        std::cout << boost::format("Actual TX Rate: %.9f sps...")
                         % (usrp->get_tx_rate())
                  << std::endl
                  << std::endl;
    }

    std::vector<double> frequencies;
    if (vm.count("freq")) {
        std::vector<std::string> freq_strings;
        boost::split(freq_strings, freq_list, boost::is_any_of("\"',"));
        for (size_t ch = 0; ch < freq_strings.size(); ch++) {
            frequencies.push_back(std::stod(freq_strings[ch]));
        }
    }

    std::vector<size_t> gains;
    if (vm.count("gain")) {
        std::vector<std::string> gain_strings;
        boost::split(gain_strings, gain_list, boost::is_any_of("\"',"));
        for (size_t ch = 0; ch < gain_strings.size(); ch++) {
            gains.push_back(std::stoi(gain_strings[ch]));
        }
    }

    std::vector<std::string> antennas;
    if (vm.count("ant")) {
        std::vector<std::string> ant_strings;
        boost::split(ant_strings, ant_list, boost::is_any_of("\"',"));
        for (size_t ch = 0; ch < ant_strings.size(); ch++) {
            antennas.push_back(ant_strings[ch]);
        }
    }

    for (size_t ch = 0; ch < channel_nums.size(); ch++) {
        size_t channel = channel_nums[ch];
        if (channel_nums.size() > 1) {
            std::cout << "Configuring RX Channel " << channel << std::endl;
        }

        if (vm.count("no-dc-offset"))
            usrp->set_rx_dc_offset(false, channel);

        // set the center frequency
        if (vm.count("freq")) {
            freq = (frequencies.size() > ch) ? frequencies[ch] : frequencies[0];
            freq = freq - if_freq;
            if (freq < 5e6) {
                throw std::runtime_error("Frequency should be given in Hz.\n" +
                                         std::to_string(freq) + "Hz is probably not what you meant!");
            }
            std::cout << boost::format("Setting RX Freq: %f MHz...") % (freq / 1e6)
                      << std::endl;
            std::cout << boost::format("Setting RX LO Offset: %f MHz...") % (lo_offset / 1e6)
                      << std::endl;
            uhd::tune_request_t tune_request(freq, lo_offset);
            if (vm.count("int-n"))
                tune_request.args = uhd::device_addr_t("mode_n=integer");
            usrp->set_rx_freq(tune_request, channel);
            std::cout << boost::format("Actual RX Freq: %f MHz...")
                             % (usrp->get_rx_freq(channel) / 1e6)
                      << std::endl
                      << std::endl;
        }

        // set the rf gain(s)
        if (gains.size()) {
            size_t gain = (gains.size() > ch) ? gains[ch] : gains[0];
            std::cout << boost::format("Setting RX Gain: %f dB...") % gain << std::endl;
            usrp->set_rx_gain(gain, channel);
            std::cout << boost::format("Actual RX Gain: %f dB...")
                             % usrp->get_rx_gain(channel)
                      << std::endl
                      << std::endl;
        }

        // set the IF filter bandwidth
        if (vm.count("bw")) {
            std::cout << boost::format("Setting RX Bandwidth: %f MHz...") % (bw / 1e6)
                      << std::endl;
            usrp->set_rx_bandwidth(bw, channel);
            std::cout << boost::format("Actual RX Bandwidth: %f MHz...")
                             % (usrp->get_rx_bandwidth(channel) / 1e6)
                      << std::endl
                      << std::endl;
        }

        // set the antenna(s)
        if (antennas.size()) {
            std::string ant = (antennas.size() > ch) ? antennas[ch] : antennas[0];
            std::cout << boost::format("Setting Antenna: %s") % ant << std::endl;
            usrp->set_rx_antenna(ant, channel);
            std::cout << boost::format("Actual Antenna: %s")
                             % usrp->get_rx_antenna(channel)
                      << std::endl
                      << std::endl;
        }
    }

    if (enable_tx) {

        if (enable_mixer) {
            // The CW is the LO of an external mixer and the USRP RX is the IF of that mixer.
            // Calculate the LO from the actual RX frequency, so that the mixer product
            // lands on the RX center frequency. Three LO's put the RF on the IF:
            //   rf = lo + if  (difference product, lo below the RF, not inverted)
            //   rf = if - lo  (sum product, lo below the IF, not inverted)
            //   rf = lo - if  (difference product, lo above the RF, inverted spectrum)
            // The first two are mutually exclusive and both give lo = |rf - if|.
            double if_freq_actual = usrp->get_rx_freq(mixer_rx_channel);
            mixer_sum = (not mixer_lsb) and (if_freq_actual > mixer_freq);
            tx_freq = mixer_lsb ? mixer_freq + if_freq_actual : fabs(mixer_freq - if_freq_actual);

            std::cout << boost::format("Mixer on channel %u. RF: %f MHz, IF: %f MHz, %s%s")
                             % (uint32_t)mixer_rx_channel % (mixer_freq / 1e6)
                             % (if_freq_actual / 1e6) % (mixer_lsb ? "LSB" : "USB")
                             % (mixer_sum ? " (sum product)" : "")
                      << std::endl;

            uhd::freq_range_t tx_range = usrp->get_tx_freq_range(active_tx_chan);
            if (tx_freq < tx_range.start() or tx_freq > tx_range.stop()) {
                throw std::runtime_error(
                    str(boost::format("Calculated mixer LO of %f MHz is outside of the TX range "
                                      "of %f - %f MHz.")
                        % (tx_freq / 1e6) % (tx_range.start() / 1e6) % (tx_range.stop() / 1e6)));
            }
        }

        // Freq
        if (tx_freq < 5e6) {
            throw std::runtime_error("TX frequency should be given in Hz.\n" +
                                     std::to_string(tx_freq) + "Hz is probably not what you meant!");
        }

        uhd::tune_request_t tune_request(tx_freq, tx_lo_offset);
        if (vm.count("int-n"))
            tune_request.args = uhd::device_addr_t("mode_n=integer");

        for (size_t ch = 0; ch < tx_channel_nums.size(); ch++) {
            size_t tx_channel = tx_channel_nums[ch];
            bool muted = (tx_channel != active_tx_chan);

            if (tx_channel_nums.size() > 1) {
                std::cout << "Configuring TX Channel " << tx_channel
                          << (muted ? " (muted)" : "") << std::endl;
            }

            // Freq. Note that on the AD9361 the TX LO is shared between channels.
            std::cout << boost::format("Setting TX Freq: %f MHz...") % (tx_freq / 1e6)
                      << std::endl;
            std::cout << boost::format("Setting TX LO Offset: %f MHz...") % (tx_lo_offset / 1e6)
                      << std::endl;
            usrp->set_tx_freq(tune_request, tx_channel);
            std::cout << boost::format("Actual TX Freq: %f MHz...")
                             % (usrp->get_tx_freq(tx_channel) / 1e6)
                      << std::endl
                      << std::endl;

            // Gain. Muted channels transmit zeros at the lowest gain available.
            double gain = muted ? usrp->get_tx_gain_range(tx_channel).start() : (double)tx_gain;
            std::cout << boost::format("Setting TX Gain: %f dB...") % gain << std::endl;
            usrp->set_tx_gain(gain, tx_channel);
            std::cout << boost::format("Actual TX Gain: %f dB...")
                             % usrp->get_tx_gain(tx_channel)
                      << std::endl
                      << std::endl;

            // Antenna
            if (vm.count("tx-ant")) {
                std::cout << boost::format("Setting TX Antenna: %s") % tx_ant << std::endl;
                usrp->set_tx_antenna(tx_ant, tx_channel);
                std::cout << boost::format("Actual TX Antenna: %s")
                                 % usrp->get_tx_antenna(tx_channel)
                          << std::endl
                          << std::endl;
            }

            // Bandwidth. Note that the AD9361 shares the analog filter between TX channels.
            if (vm.count("tx-bw")) {
                std::cout << boost::format("Setting TX Bandwidth: %f MHz...") % (tx_bw / 1e6)
                          << std::endl;
                usrp->set_tx_bandwidth(tx_bw, tx_channel);
            }
            std::cout << boost::format("Actual TX Bandwidth: %f MHz...")
                             % (usrp->get_tx_bandwidth(tx_channel) / 1e6)
                      << std::endl
                      << std::endl;
        }

        if (enable_mixer) {
            // the RF frequency that the coerced LO and RX frequency actually result in
            double if_freq_actual = usrp->get_rx_freq(mixer_rx_channel);
            double lo_actual = usrp->get_tx_freq(active_tx_chan);
            if (mixer_lsb)
                mixer_rf = lo_actual - if_freq_actual;
            else if (mixer_sum)
                mixer_rf = if_freq_actual - lo_actual;
            else
                mixer_rf = lo_actual + if_freq_actual;
            std::cout << boost::format("Actual Mixer RF: %f MHz...") % (mixer_rf / 1e6)
                      << std::endl
                      << std::endl;
        }
    }

    std::this_thread::sleep_for(std::chrono::milliseconds(int64_t(1000 * setup_time)));

    size_t channel = channel_nums[0];

    // check Ref and LO Lock detect
    if (not vm.count("skip-lo")) {
        check_locked_sensor(usrp->get_rx_sensor_names(channel),
            "lo_locked",
            [usrp, channel](const std::string& sensor_name) {
                return usrp->get_rx_sensor(sensor_name, channel);
            },
            setup_time);
        if (actual_clock_source == "mimo") {
            check_locked_sensor(usrp->get_mboard_sensor_names(0),
                "mimo_locked",
                [usrp](const std::string& sensor_name) {
                    return usrp->get_mboard_sensor(sensor_name);
                },
                setup_time);
        }
        if (actual_clock_source == "external") {
            check_locked_sensor(usrp->get_mboard_sensor_names(0),
                "ref_locked",
                [usrp](const std::string& sensor_name) {
                    return usrp->get_mboard_sensor(sensor_name);
                },
                setup_time);
        }
        if (actual_clock_source == "gpsdo") {
            check_locked_sensor(usrp->get_mboard_sensor_names(0),
                "ref_locked",
                [usrp](const std::string& sensor_name) {
                    return usrp->get_mboard_sensor(sensor_name);
                },
                setup_time);
        }
    }

    // reset usrp time to prepare for transmit/receive
    std::cout << boost::format("Setting device timestamp to current time...") << std::endl;

    struct vrt_time_ps time_now = vrt_time_now();

    // seed random generator with the current time
    srand((unsigned)(time_now.frac_ps/1000000 + time_now.seconds));

    // Non-PPS
    usrp->set_time_now(uhd::time_spec_t((int64_t)time_now.seconds, (double)time_now.frac_ps / 1e12));

    // PPS
    if (actual_time_source == "external") {
        uint32_t usrp_seconds;
        do {
            time_now = vrt_time_now();
            int64_t integer_time = (int64_t)((double)time_now.seconds + (double)time_now.frac_ps/1e12 + 2.0 - pps_offset);
            uhd::time_spec_t set_pps_time = uhd::time_spec_t(integer_time, (double)pps_offset);
            std::cout << boost::format("Wait for PPS sync...") << std::endl;
            usrp->set_time_unknown_pps(set_pps_time);
            boost::this_thread::sleep_for(boost::chrono::milliseconds(2100));
            time_now = vrt_time_now();
            usrp_seconds = usrp->get_time_now().get_full_secs();
        } while (usrp_seconds != time_now.seconds);

        timestamp_calibration_time = (uint32_t)usrp_seconds;
        std::cout << boost::format("Done...") << std::endl;
    }

    if (actual_clock_source=="gpsdo") {
        // Check PPS and compare UHD device time to GPS time
        uhd::sensor_value_t gps_time   = usrp->get_mboard_sensor("gps_time");
        uhd::time_spec_t last_pps_time = usrp->get_time_last_pps();

        // we only care about the full seconds
        signed gps_seconds;
        long long pps_seconds;

        do {
            std::cout << "\nTrying to align the device time to GPS time..." << std::endl;

            gps_time = usrp->get_mboard_sensor("gps_time");

            // set the device time to the GPS time
            // getting the GPS time returns just after the PPS edge, so just add a
            // second and set the device time at the next PPS edge
            usrp->set_time_next_pps(uhd::time_spec_t(gps_time.to_int() + 1.0));
            // allow some time to make sure the PPS has come…
            std::this_thread::sleep_for(std::chrono::milliseconds(1100));
            //…then ask
            gps_seconds = usrp->get_mboard_sensor("gps_time").to_int();
            pps_seconds = usrp->get_time_last_pps().to_ticks(1.0);
        } while (pps_seconds != gps_seconds);

        timestamp_calibration_time = pps_seconds;

        if (pps_seconds == gps_seconds) {
                std::cout << "GPS and UHD Device time are aligned.\n";
            } else {
                std::cout << "Could not align UHD Device time to GPS time. Giving up.\n";
            }
            std::cout << boost::format("last_pps: %ld vs gps: %ld.") % pps_seconds % gps_seconds
                  << std::endl;

        std::cout << boost::format("GPS Epoch time at last PPS: %.6f seconds\n")
                         % usrp->get_mboard_sensor("gps_time").to_real();
        std::cout << boost::format("UHD Device time last PPS:   %.6f seconds\n")
                         % (usrp->get_time_last_pps().get_real_secs());
        std::cout << boost::format("UHD Device time right now:  %.6f seconds\n")
                         % (usrp->get_time_now().get_real_secs());
        time_now = vrt_time_now();
        std::cout << boost::format("PC Clock time:              %.9f seconds\n") % ((double)time_now.seconds + (double)time_now.frac_ps / 1e12);  //time(NULL);
    } else {
        std::cout << boost::format("UHD Device time last PPS:   %.6f seconds\n")
                         % (usrp->get_time_last_pps().get_real_secs());
        std::cout << boost::format("UHD Device time right now:  %.6f seconds\n")
                         % (usrp->get_time_now().get_real_secs());
        time_now = vrt_time_now();
        std::cout << boost::format("PC Clock time:              %.9f seconds\n") % ((double)time_now.seconds + (double)time_now.frac_ps / 1e12);
    }

    // TX
    std::thread transmit_thread;
    uhd::tx_streamer::sptr tx_stream;

    if (enable_tx) {
        uhd::stream_args_t tx_stream_args("sc16", "sc16");
        tx_stream_args.channels = tx_channel_nums;
        tx_stream = usrp->get_tx_stream(tx_stream_args);

        // start thread
        if (enable_cw) {
            std::cout << boost::format("Transmitting CW, amplitude %.3f, tone offset %f Hz...")
                             % cw_amplitude % cw_tone
                      << std::endl;
            transmit_thread = std::thread([&]() {
                cw_transmit_worker(tx_stream, cw_amplitude, cw_tone, rate, tx_channel_nums,
                                   active_tx_index, priority);
            });
        } else {
            transmit_thread = std::thread([&]() {
                transmit_worker(usrp, tx_stream, zmq_transmit, tx_freq, tx_lo_offset, tx_gain,
                                enable_gpio, gpio_delay, tx_channel_nums, active_tx_chan,
                                active_tx_index, priority);
            });
        }
    }

    if (priority)
        uhd::set_thread_priority_safe();

    // RX

    if (total_num_samps == 0) {
        std::signal(SIGINT, &sig_int_handler);
        std::cout << "Press Ctrl + C to stop streaming..." << std::endl;
    }

    unsigned long long num_requested_samples = total_num_samps;
    bool int_second             = (bool)vm.count("int-second");

    // fixed buffer size
    size_t samps_per_buff = VRT_SAMPLES_PER_PACKET; // spb

    uint32_t buffer[VRT_DATA_PACKET_SIZE];

    uhd::rx_metadata_t md;
    std::vector<std::vector<std::complex<short>>> buffs(
        channel_nums.size(), std::vector<std::complex<short>>(samps_per_buff));
    // create a vector of pointers to point to each of the channel buffers
    std::vector<std::complex<short>*> buff_ptrs;
    for (size_t i = 0; i < buffs.size(); i++) {
        buff_ptrs.push_back(&buffs[i].front());
    }
    UHD_ASSERT_THROW(buffs.size() == channel_nums.size());

    // De-inversion of the mixer channel, if requested. Both are loop invariant, so
    // without a mixer this costs a single not-taken branch per received buffer.
    const bool deinvert = enable_mixer and mixer_lsb and deinvert_mixer;
    std::complex<short>* const deinvert_buff = deinvert ? buff_ptrs[active_tx_index] : nullptr;

    bool overflow_message = true;
    bool first_frame = true;

    bool ref_locked = true;
    bool ref_locked_state = true;

    // PPS (--pps): rate of the device clock against the PPS, from the device time latched at
    // each edge. The LO runs from the same clock, so this is the error of the LO.
    vrt_pps_rate pps_rate;
    uhd::time_spec_t pps_edge_time(0.0);
    bool pps_have_edge = false;
    int64_t pps_second = 0; // seconds counted by the PPS edges

    // time keeping
    auto start_time = std::chrono::steady_clock::now();
    // auto stop_time =
    //     start_time + std::chrono::milliseconds(int64_t(1000 * time_requested));

    // setup streaming
    // uhd::stream_cmd_t stream_cmd((num_requested_samples == 0)
    //                                  ? uhd::stream_cmd_t::STREAM_MODE_START_CONTINUOUS
    //                                  : uhd::stream_cmd_t::STREAM_MODE_NUM_SAMPS_AND_DONE);
    // stream_cmd.num_samps  = size_t(num_requested_samples);
    uhd::stream_cmd_t stream_cmd(uhd::stream_cmd_t::STREAM_MODE_START_CONTINUOUS);

    if (int_second || channel_nums.size() > 1) {
        stream_cmd.time_spec  = usrp->get_time_now().get_full_secs() + 1;
        stream_cmd.stream_now = false;
    }
    else {
        stream_cmd.time_spec  = uhd::time_spec_t();
        stream_cmd.stream_now = true;
    }
    rx_stream->issue_stream_cmd(stream_cmd);

    // Track time and samps between updating the BW summary
    auto last_update                     = start_time;
    auto last_context                    = start_time - std::chrono::milliseconds(2*VRT_CONTEXT_INTERVAL);
    unsigned long long last_update_samps = 0;

    // if (int_second) {
    //     stop_time += std::chrono::milliseconds(int64_t(1000.0*(double)(stream_cmd.time_spec.get_real_secs()-usrp->get_time_now().get_real_secs())));
    // }

    if (total_time > 0)
        num_requested_samples = total_time * rate;

    // Run this loop until either time expired (if a duration was given), until
    // the requested number of samples were collected (if such a number was
    // given), or until Ctrl-C was pressed.

    uint32_t frame_count = 0;

    // flush merge queue
    if (merge)
        for (size_t m = 0; m < merge_zmq.size(); m++)
            while ( zmq_recv(merge_zmq[m], buffer, 100000, ZMQ_NOBLOCK) > 0 ) { }

    while (not stop_signal_called
           and (num_requested_samples > num_total_samps or num_requested_samples == 0)) {
           // and (time_requested == 0.0 or std::chrono::steady_clock::now() <= stop_time)) {
        const auto now = std::chrono::steady_clock::now();

        size_t num_rx_samps =
            rx_stream->recv(buff_ptrs, samps_per_buff, md, 3.0, false);

        if (md.error_code == uhd::rx_metadata_t::ERROR_CODE_TIMEOUT) {
            std::cout << boost::format("Timeout while streaming") << std::endl;
            break;
        }
        if (md.error_code == uhd::rx_metadata_t::ERROR_CODE_OVERFLOW) {
            if (overflow_message) {
                // overflow_message = false;
                std::cerr
                    << boost::format(
                           "Got an overflow indication. Host does not consume data fast enough (%fMB/s).\n")
                           % (usrp->get_rx_rate() * sizeof(std::complex<short>) / 1e6);
                if (!continue_on_bad_packet)
                    break;
            }
            continue;
        }
        if (md.error_code != uhd::rx_metadata_t::ERROR_CODE_NONE) {
            std::string error = str(boost::format("Receiver error: %s") % md.strerror());
            if (continue_on_bad_packet) {
                std::cerr << error << std::endl;
                continue;
            } else
                throw std::runtime_error(error);
        }

        if (deinvert) {
            // Mirror the spectrum of the mixer channel by conjugating the samples.
            // Q is clamped, so that the most negative value does not overflow.
            for (size_t i = 0; i < num_rx_samps; i++) {
                deinvert_buff[i] = std::complex<short>(
                    deinvert_buff[i].real(), -std::max(deinvert_buff[i].imag(), (short)-32767));
            }
        }

        if (first_frame) {
            std::cout << boost::format(
                             "First frame: %u samples, %u full secs, %.09f frac secs")
                             % num_rx_samps % md.time_spec.get_full_secs()
                             % md.time_spec.get_frac_secs()
                      << std::endl;
            first_frame = false;
            stream_cmd.stream_now = false;
            last_update = now;
        }

        const auto time_since_last_context = now - last_context;
        if (time_since_last_context > std::chrono::milliseconds(VRT_CONTEXT_INTERVAL)) {

            last_context = now;

            // VITA 49
            /* Initialize to reasonable values */
            struct vrt_packet pc;
            vrt_init_packet(&pc);


            /* VRT Configure. Note that context packets cannot have a trailer word. */
            vrt_init_context_packet(&pc);

            pc.fields.integer_seconds_timestamp = md.time_spec.get_full_secs();
            pc.fields.fractional_seconds_timestamp = (uint64_t)1e12 * md.time_spec.get_frac_secs();

            // PPS: the device time latched at the last edge
            uhd::time_spec_t last_pps(0.0);
            bool pps_present = false;
            if (actual_time_source == "external") {
                last_pps    = usrp->get_time_last_pps();
                pps_present = md.time_spec.get_full_secs() - last_pps.get_full_secs() < 3;

                if (not pps_present) {
                    // measure again from the edges after the gap
                    pps_rate.reset();
                    pps_have_edge = false;
                } else if (not pps_have_edge or last_pps != pps_edge_time) {
                    if (pps_have_edge) {
                        // must be a whole number of seconds after the previous edge
                        const double dt = (last_pps - pps_edge_time).get_real_secs();
                        const int64_t k = llround(dt);
                        if (k < 1 or fabs(dt - (double)k) > (double)k * 20e-6)
                            pps_rate.reset();
                        pps_second += std::max<int64_t>(k, 1);
                    }
                    pps_rate.add(pps_second, {(int64_t)last_pps.get_full_secs(),
                                              (uint64_t)llround(last_pps.get_frac_secs() * 1e12)});
                    pps_edge_time = last_pps;
                    pps_have_edge = true;
                }
            }
            double clock_error = 0;
            const bool clock_error_valid = pps_present and pps_rate.full() and pps_rate.rate(&clock_error);

            for (size_t ch = 0; ch < channel_nums.size(); ch++) {
                size_t channel = channel_nums[ch];

                if (actual_clock_source == "external") {
                    ref_locked = usrp->get_mboard_sensor("ref_locked").to_bool();
                    if (ref_locked_state != ref_locked) {
                        context_changed = true;
                        ref_locked_state = ref_locked;
                        printf("External reference lock state changed: %s\n", (ref_locked ? "locked" : "unlocked"));
                    }
                }

                if (enable_temp) {
                    uhd::sensor_value_t temp = usrp->get_rx_sensor("temp", channel);
                    pc.if_context.has.temperature = true;
                    pc.if_context.temperature = temp.to_real();
                }

                if (timestamp_calibration_time != 0) {
                    pc.if_context.has.timestamp_calibration_time = true;
                    pc.if_context.timestamp_calibration_time = timestamp_calibration_time;
                }

                if (context_changed)
                    pc.if_context.context_field_change_indicator = true;
                else
                    pc.if_context.context_field_change_indicator = false;

                if (split)
                    pc.fields.stream_id = 1;
                else
                    pc.fields.stream_id = 1<<ch;
                pc.if_context.bandwidth                         = usrp->get_rx_bandwidth(channel); // 0.8*usrp->get_rx_rate(); // bandwith is set to 80% of sample rate
                pc.if_context.sample_rate                       = usrp->get_rx_rate(channel);
                // frequency that is derived from the device clock
                double device_freq;
                if (enable_mixer and channel == mixer_rx_channel) {
                    // the USRP is the IF of the external mixer, report the RF frequency
                    pc.if_context.rf_reference_frequency        = mixer_rf;
                    pc.if_context.if_reference_frequency        = usrp->get_rx_freq(channel);
                    device_freq                                 = mixer_rf; // the mixer LO is the TX
                } else {
                    device_freq                                 = usrp->get_rx_freq(channel);
                    pc.if_context.rf_reference_frequency        = device_freq+if_freq;
                    pc.if_context.if_reference_frequency        = if_freq; // 0 for Zero-IF
                }
                // LO error measured against the PPS (true RF frequency = RF reference frequency
                // + offset). Only sent while there is a measurement over a full window of edges.
                // It moves with every edge, so it does not count as a context change.
                pc.if_context.has.rf_reference_frequency_offset = clock_error_valid;
                pc.if_context.rf_reference_frequency_offset     = clock_error_valid ? clock_error * device_freq : 0;
                pc.if_context.if_band_offset                    = lo_offset;  //todo
                pc.if_context.gain.stage1                       = usrp->get_rx_gain(channel);
                pc.if_context.gain.stage2                       = 0;

                pc.if_context.state_and_event_indicators.has.reference_lock = true;
                pc.if_context.state_and_event_indicators.reference_lock = (((actual_clock_source == "external") or (actual_clock_source=="gpsdo")) and ref_locked);

                pc.if_context.state_and_event_indicators.has.calibrated_time = true;
                pc.if_context.state_and_event_indicators.calibrated_time = ((actual_time_source=="external") or (actual_clock_source=="gpsdo"));

                if (enable_mixer and channel == mixer_rx_channel) {
                    // high-side LO injection mirrors the spectrum, unless it is undone on RX
                    pc.if_context.state_and_event_indicators.has.spectral_inversion = true;
                    pc.if_context.state_and_event_indicators.spectral_inversion = mixer_lsb and not deinvert;
                }

                // timestamp_adjustment
                if (actual_time_source=="external") {
                    double pps_frac_time = last_pps.get_frac_secs();

                    if (pps_present) {
                        pps_frac_time -= pps_offset;
                        if (pps_frac_time > 0.5)
                            pps_frac_time -= 1;
                        // pps_frac_time is how far the stream time is ahead of the PPS. VITA 49.0
                        // (Rule 7.1.5.13-1) adds the adjustment to the timestamps, so it is the negative.
                        pc.if_context.has.timestamp_adjustment = true;
                        pc.if_context.timestamp_adjustment = -(int64_t)(pps_frac_time*1e12);
                    } else {
                        pc.if_context.has.timestamp_adjustment = false;
                    }
                } else {
                    pc.if_context.has.timestamp_adjustment = false;
                }

                pc.header.packet_count = vrt_next_context_count(pc.fields.stream_id, split ? ch : 0);
                int32_t rv = vrt_write_packet(&pc, buffer, VRT_DATA_PACKET_SIZE, true);
                if (rv < 0) {
                    fprintf(stderr, "Failed to write packet: %s\n", vrt_string_error(rv));
                }

                // ZMQ
                if (split)
                    zmq_send (zmq_server[ch], buffer, rv*4, 0);
                else
                    zmq_send (zmq_server[0], buffer, rv*4, 0);

            }
            context_changed = false;
        }

        num_total_samps += num_rx_samps;

        p.fields.integer_seconds_timestamp = md.time_spec.get_full_secs();
        p.fields.fractional_seconds_timestamp = (uint64_t)1e12 * md.time_spec.get_frac_secs();
        p.header.packet_count = (uint8_t)frame_count%16;

        for (size_t i = 0; i < buffs.size(); i++) {
            size_t channel = channel_nums[i];
            p.body = (char*)buff_ptrs[i];
            if (split)
                p.fields.stream_id = 1;
                else
                p.fields.stream_id = 1<<i;
            zmq_msg_t msg;
            int rc = zmq_msg_init_size (&msg, VRT_DATA_PACKET_SIZE*4);
            int32_t rv = vrt_write_packet(&p, zmq_msg_data(&msg), VRT_DATA_PACKET_SIZE, true);

            // VRT
            if (split)
                zmq_msg_send(&msg, zmq_server[i], 0);
            else
                zmq_msg_send(&msg, zmq_server[0], 0);
            zmq_msg_close(&msg);

        }

        // Merge
        if (merge) {
            int mergelen;
            for (size_t m = 0; m < merge_zmq.size(); m++) {
                while ( (mergelen = zmq_recv(merge_zmq[m], buffer, 100000, ZMQ_NOBLOCK)) > 0  ) {

                    if (split) {
                        for (size_t ch = 0; ch < channel_nums.size(); ch++) {
                            zmq_msg_t msg;
                            zmq_msg_init_size (&msg, mergelen);
                            memcpy (zmq_msg_data(&msg), buffer, mergelen);
                            zmq_msg_send(&msg, zmq_server[ch], 0);
                            zmq_msg_close(&msg);
                        }
                    } else {
                        zmq_msg_t msg;
                        zmq_msg_init_size (&msg, mergelen);
                        memcpy (zmq_msg_data(&msg), buffer, mergelen);
                        zmq_msg_send(&msg, zmq_server[0], 0);
                        zmq_msg_close(&msg);
                    }
                }
            }
        }

        frame_count++;

        // Control
        int len = zmq_recv(zmq_control, buffer, 100000, ZMQ_NOBLOCK);
        if (len > 0) {
            printf("-> Control context received\n");

            struct vrt_header h;
            struct vrt_fields f;

            int32_t offset = 0;
            int32_t size = ZMQ_BUFFER_SIZE;
            int32_t rv = vrt_read_header(buffer + offset, size - offset, &h, true);

            /* Parse header */
            if (rv < 0) {
                fprintf(stderr, "Failed to parse header: %s\n", vrt_string_error(rv));
                break;
            }
            offset += rv;

            if (h.packet_type == VRT_PT_IF_CONTEXT) {
                // Context

                /* Parse fields */
                rv = vrt_read_fields(&h, buffer + offset, size - offset, &f, true);
                if (rv < 0) {
                    fprintf(stderr, "Failed to parse fields section: %s\n", vrt_string_error(rv));
                    break;
                }
                offset += rv;

                struct vrt_if_context c;
                rv = vrt_read_if_context(buffer + offset, ZMQ_BUFFER_SIZE - offset, &c, true);
                if (rv < 0) {
                    fprintf(stderr, "Failed to parse IF context section: %s\n", vrt_string_error(rv));
                    break;
                }

                // Channel: stream ID bit = position in --usrp-channel, as in the data stream
                size_t ch = 0;
                while (ch < channel_nums.size() and not (f.stream_id & (1u << ch)))
                    ch++;

                if (ch == channel_nums.size()) {
                    printf("    Ignoring control context: stream ID 0x%08x matches no RX channel.\n", f.stream_id);
                } else {
                    uint32_t control_channel = channel_nums[ch];

                    printf("    Channel: %u\n", control_channel);

                    bool mixed_channel = enable_mixer and (control_channel == mixer_rx_channel);

                    // not timed by a GPIO command of the transmit thread
                    std::lock_guard<std::mutex> cmd_lock(usrp_cmd_mutex);

                    if (c.has.if_band_offset and not mixed_channel) {
                        lo_offset = c.if_band_offset;
                    }

                    if ((c.has.rf_reference_frequency || c.has.if_band_offset) and mixed_channel) {
                        printf("    Ignoring frequency change on the mixer channel.\n");
                    } else if (c.has.rf_reference_frequency || c.has.if_band_offset) {
                        if (c.has.rf_reference_frequency)
                            freq = (double)round(c.rf_reference_frequency);
                        std::cout << boost::format("    Setting RX Freq: %f MHz...") % (freq / 1e6)
                                  << std::endl;
                        std::cout << boost::format("    Setting RX LO Offset: %f MHz...") % (lo_offset / 1e6)
                                  << std::endl;
                        uhd::tune_request_t tune_request(freq, lo_offset);
                        if (vm.count("int-n"))
                            tune_request.args = uhd::device_addr_t("mode_n=integer");
                        usrp->set_rx_freq(tune_request, control_channel);
                        std::cout << boost::format("    Actual RX Freq: %f MHz...")
                                         % (usrp->get_rx_freq(control_channel) / 1e6)
                                  << std::endl;
                    }
                    if (c.has.gain) {
                        double gain = c.gain.stage1;
                        std::cout << boost::format("    Setting RX Gain: %f dB...") % gain << std::endl;
                        usrp->set_rx_gain(gain, control_channel);
                        std::cout << boost::format("    Actual RX Gain: %f dB...")
                                         % usrp->get_rx_gain(control_channel)
                                  << std::endl;
                    }

                    last_context = start_time - std::chrono::milliseconds(2*VRT_CONTEXT_INTERVAL); // Trigger context update (next)

                    context_changed = true;

                }
            }
        }

        if (bw_summary) {
            last_update_samps += num_rx_samps;
            const auto time_since_last_update = now - last_update;
            if (time_since_last_update > std::chrono::seconds(1)) {

                const double time_since_last_update_s =
                    std::chrono::duration<double>(time_since_last_update).count();
                const double rate = double(last_update_samps) / time_since_last_update_s;

                last_update_samps = 0;
                last_update       = now;

                std::cout << "\t" << boost::format("%.6f") % (rate / 1e6) << " Msps, ";

                for (size_t j = 0; j < buffs.size(); j++) {
                    size_t channel = channel_nums[j];

                    double max_iq = 0;
                    double avg_i = 0;
                    double avg_q = 0;
                    uint32_t clip_iq = 0;

                    double datatype_max = 32767.;

                    for (int i=0; i < num_rx_samps; i++ ) {
                        std::complex<int16_t> sample = buff_ptrs[j][i];
                        max_iq = fmax(max_iq, fmax(fabs(sample.real()), fabs(sample.imag())));
                        if (fabs(sample.real()) > datatype_max*0.99 || fabs(sample.imag()) > datatype_max*0.99)
                            clip_iq++;
                        avg_i += sample.real()/32767.0;
                        avg_q += sample.imag()/32767.0;
                    }

                    std::cout << "CH" << boost::format("%u") % channel << ": ";
                    std::cout << boost::format("%3.0f") % (20*log10(max_iq/datatype_max)) << " dBFS (";
                    std::cout << boost::format("%2.0f") % ceil(log2(max_iq)+1) << "/";
                    std::cout << (int)ceil(log2(datatype_max)+1) << " bits), ";
                    std::cout << "" << boost::format("%2.0f") % (100.0*clip_iq/num_rx_samps) << "% clip. ";
                    if (vm.count("no-dc-offset"))
                        std::cout << "" << boost::format("%3.1f/%3.1f") % (100.0*avg_i/num_rx_samps) % (100.0*avg_q/num_rx_samps) << "% DC. ";
                }
                std::cout << std::endl;

            }
        }
    }

    const auto actual_stop_time = std::chrono::steady_clock::now();

    stream_cmd.stream_mode = uhd::stream_cmd_t::STREAM_MODE_STOP_CONTINUOUS;
    rx_stream->issue_stream_cmd(stream_cmd);
    rx_stream.reset();

    // clean up transmit worker
    stop_signal_called = true;
    if (enable_tx) {
        transmit_thread.join();
        tx_stream.reset();
    }

    usrp.reset();

    if (stats) {
        std::cout << std::endl;
        const double actual_duration_seconds =
            std::chrono::duration<float>(actual_stop_time - start_time).count();

        std::cout << boost::format("Received %d samples in %f seconds") % num_total_samps
                         % actual_duration_seconds
                  << std::endl;
        const double rate = (double)num_total_samps / actual_duration_seconds;
        std::cout << (rate / 1e6) << " Msps" << std::endl;
    }

    // wait for ZMQ a bit
    std::this_thread::sleep_for(std::chrono::milliseconds(int64_t(1000 * setup_time)));

    // finished
    std::cout << std::endl << "Done!" << std::endl << std::endl;

    return EXIT_SUCCESS;
}
