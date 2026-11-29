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

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
// #include <complex>
#include <csignal>
#include <fstream>
#include <iostream>
#include <thread>
#include <vector>

// VRT
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <vrt/vrt_read.h>
#include <vrt/vrt_string.h>
#include <vrt/vrt_types.h>
#include <vrt/vrt_util.h>

#include <complex.h>
// #include <fftw3.h>

// TCP
#include <unistd.h>
#include <arpa/inet.h>
#include <sys/socket.h>
#include <sys/types.h>
#include <sys/time.h>
#include <netinet/in.h>
#include <fcntl.h>

// RTL-SDR
#define closesocket close
#define SOCKADDR struct sockaddr
#define SOCKET int
#define SOCKET_ERROR -1

enum RTL_TCP_COMMANDS {
    SET_FREQUENCY             = 0x01,   /* sets frequency - amending hi word of SET_FREQ_HI32 if present */
    SET_FREQ_HI32             = 0x56,   /* in addition to SET_FREQUENCY */
    SET_SAMPLE_RATE           = 0x02,
    SET_GAIN_MODE             = 0x03,
    SET_GAIN                  = 0x04,
    SET_FREQUENCY_CORRECTION  = 0x05,
    SET_IF_STAGE              = 0x06,
    SET_TEST_MODE             = 0x07,
    SET_AGC_MODE              = 0x08,
    SET_DIRECT_SAMPLING       = 0x09,
    SET_OFFSET_TUNING         = 0x0A,
    SET_RTL_CRYSTAL           = 0x0B,
    SET_TUNER_CRYSTAL         = 0x0C,
    SET_TUNER_GAIN_BY_INDEX   = 0x0D,
#if 1
    /* development branch since 2018-10-03 */
    SET_BIAS_TEE              = 0x0E,
    SET_TUNER_BANDWIDTH       = 0x40,
#else
    /* prev code - used in ExtIO - to build compatible rtl_tcp.exe */
    SET_TUNER_BANDWIDTH       = 0x0E,
    SET_BIAS_TEE              = 0x0F
#endif
    UDP_ESTABLISH             = 0x41,
    UDP_TERMINATE             = 0x42,
    SET_I2C_TUNER_REGISTER    = 0x43,   /* for experiments: 32 bit data word:
                                         * 31 .. 20: register (12 bits)
                                         * 19 .. 12: mask (8 bits)
                                         * 11 ..  0: data (12 bits) */
    SET_I2C_TUNER_OVERRIDE    = 0x44,   /* encoding as with SET_I2C_TUNER_REGISTER
                                         * data (bits 11 .. 0) > 255 removes override */
    SET_TUNER_BW_IF_CENTER    = 0x45,   /* freq from SET_FREQUENCY stays in center;
                                         * the bandwidth (from SET_TUNER_BANDWIDTH)
                                         * is set to be centered at given IF frequency */
    SET_TUNER_IF_MODE         = 0x46,   /* set tuner IF mode - or gain */
    SET_SIDEBAND              = 0x47,   /* Mixer Sideband for R820T */
    REPORT_I2C_REGS           = 0x48,   /* perodically report I2C registers
                                         * - if reverse channel is enabled */

    GPIO_SET_OUTPUT_MODE      = 0x49,   /* rtlsdr_set_gpio_output() */
    GPIO_SET_INPUT_MODE       = 0x50,   /* rtlsdr_set_gpio_input() */
    GPIO_GET_IO_STATUS        = 0x51,   /* rtlsdr_set_gpio_status() */
    GPIO_WRITE_PIN            = 0x52,   /* rtlsdr_set_gpio_output() and rtlsdr_set_gpio_bit() */
    GPIO_READ_PIN             = 0x53,   /* rtlsdr_get_gpio_bit() */
    GPIO_GET_BYTE             = 0x54,   /* rtlsdr_get_gpio_byte() */

    IS_TUNER_PLL_LOCKED       = 0x55,   /* rtlsdr_is_tuner_PLL_locked() */

    /* SET_FREQ_HI32          = 0x56,    * rtlsdr_set_center_freq64() */
};

#include "vrt-tools.h"

namespace po = boost::program_options;

// A client that goes away must not kill us with SIGPIPE.
#ifdef MSG_NOSIGNAL
#define SEND_FLAGS MSG_NOSIGNAL
#else
#define SEND_FLAGS 0
#endif

#define RTL_TCP_COMMAND_SIZE (5)

// Gains of the R820T in tenths of a dB, for SET_TUNER_GAIN_BY_INDEX. We
// announce this tuner to the client, so this is the table it selects from.
static const int r820t_gains[] = { 0, 9, 14, 27, 37, 77, 87, 125, 144, 157,
                                   166, 197, 207, 229, 254, 280, 297, 328,
                                   338, 364, 372, 386, 402, 421, 434, 439,
                                   445, 480, 496 };
#define R820T_GAIN_COUNT ((int)(sizeof(r820t_gains)/sizeof(r820t_gains[0])))

// The client gain is applied in software, keep it within sane limits.
#define MAX_CLIENT_GAIN_DB (100.0)

typedef struct { /* structure size must be multiple of 2 bytes */
    char magic[4];
    uint32_t tuner_type;
    uint32_t tuner_gain_count;
} dongle_info_t;


static volatile sig_atomic_t stop_signal_called = 0;
void sig_int_handler(int)
{
    stop_signal_called = 1;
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

/* Uniform random numbers in [0,1) for the dither (xorshift64). */
struct dither_rng {
    uint64_t state = 0x9E3779B97F4A7C15ull;

    inline float next()
    {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        return (float)(state >> 40) * (1.0f/16777216.0f); // 24 bits
    }
};

/* Convert one component of a 16 bit sample to the unsigned 8 bit format of
 * rtl_tcp. Zero lies between 127 and 128 there, so with a factor of 1/256 the
 * full 16 bit range covers 0 to 255 exactly. Anything outside saturates.
 *
 * dither is a random value with a triangular distribution between -1 and 1,
 * or 0 for no dither. With it the 8 bit values average to the scaled sample
 * plus 127.5 exactly, for every sample value and every factor. */
inline uint8_t to_rtl_u8(int16_t sample, float factor, float dither, bool* clipped)
{
    const float value = std::floor((float)sample * factor + dither) + 128.0f;

    if (value < 0.0f) {
        *clipped = true;
        return 0;
    }
    if (value > 255.0f) {
        *clipped = true;
        return 255;
    }
    return (uint8_t)value;
}

/* Open the socket the rtl_tcp clients connect to. Returns -1 on failure. */
static int open_listen_socket(const std::string& address, uint16_t port)
{
    struct sockaddr_in local;
    struct linger ling = {1,0};
    int r = 1;

    memset(&local, 0, sizeof(local));
    local.sin_family = AF_INET;
    local.sin_port = htons(port);
    if (inet_pton(AF_INET, address.c_str(), &local.sin_addr) != 1) {
        fprintf(stderr, "Invalid RTL-TCP address: %s\n", address.c_str());
        return -1;
    }

    int listensocket = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
    if (listensocket < 0) {
        fprintf(stderr, "Failed to create the RTL-TCP socket: %s\n", strerror(errno));
        return -1;
    }

    setsockopt(listensocket, SOL_SOCKET, SO_REUSEADDR, (char *)&r, sizeof(int));
    setsockopt(listensocket, SOL_SOCKET, SO_LINGER, (char *)&ling, sizeof(ling));

    if (bind(listensocket, (struct sockaddr *)&local, sizeof(local)) != 0) {
        fprintf(stderr, "Failed to bind RTL-TCP to %s:%d: %s\n", address.c_str(), port, strerror(errno));
        close(listensocket);
        return -1;
    }

    if (listen(listensocket, 1) != 0) {
        fprintf(stderr, "Failed to listen on %s:%d: %s\n", address.c_str(), port, strerror(errno));
        close(listensocket);
        return -1;
    }

    return listensocket;
}

int main(int argc, char* argv[])
{

    // variables to be set by po
    std::string file, type, zmq_address, rtl_address;
    uint16_t port, rtl_port, ctrl_port;
    uint32_t channel;
    float scale;
    int hwm;
    size_t num_requested_samples;
    double total_time;

    // setup the program options
    po::options_description desc("Allowed options");
    // clang-format off

    desc.add_options()
        ("help", "help message")
        // ("file", po::value<std::string>(&file)->default_value("usrp_samples.dat"), "name of the file to write binary samples to")
        // ("type", po::value<std::string>(&type)->default_value("short"), "sample type: double, float, or short")
        ("nsamps", po::value<size_t>(&num_requested_samples)->default_value(0), "total number of samples to receive")
        ("duration", po::value<double>(&total_time)->default_value(0), "total number of seconds to receive")
        ("progress", "periodically display short-term bandwidth")
        ("channel", po::value<uint32_t>(&channel)->default_value(0), "VRT channel")
        ("int-second", "align start of reception to integer second")
        ("null", "run without writing to file")
        ("continue", "don't abort on a bad packet")
        ("control", "enable SDR control (freq.)")
        ("no-dither", "do not add dither in the 16 to 8 bit conversion")
        ("scale", po::value<float>(&scale)->default_value(256.0), "divisor for the 16 to 8 bit conversion (default 256: 16 bit full scale maps to 8 bit full scale); the gain set by the client is applied on top")
        ("address", po::value<std::string>(&zmq_address)->default_value("localhost"), "VRT ZMQ address")
        ("rtl-address", po::value<std::string>(&rtl_address)->default_value("0.0.0.0"), "RTL-TCP address (default 0.0.0.0)")
        ("port", po::value<uint16_t>(&port)->default_value(50100), "VRT ZMQ port")
        ("rtl-port", po::value<uint16_t>(&rtl_port)->default_value(1234), "RTL-TCP port (default 1234)")
        ("control-port", po::value<uint16_t>(&ctrl_port)->default_value(50300), "VRT ZMQ control port")
        ("hwm", po::value<int>(&hwm)->default_value(10000), "VRT ZMQ HWM")
    ;
    // clang-format on
    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    // print the help message
    if (vm.count("help")) {
        std::cout << boost::format("VRT samples to RTL-TCP stream. %s") % desc << std::endl;
        std::cout << std::endl
                  << "This application streams data from a VRT stream "
                     "to an RTL-TCP stream.\n"
                  << std::endl;
        return ~0;
    }

    bool progress               = vm.count("progress") > 0;
    bool continue_on_bad_packet = vm.count("continue") > 0;
    bool int_second_option      = vm.count("int-second") > 0;
    bool ctrl                   = vm.count("control") > 0;
    bool dither                 = vm.count("no-dither") == 0;

    if (not (scale > 0.0f) or not std::isfinite(scale)) {
        fprintf(stderr, "argument error: scale must be larger than 0\n");
        return EXIT_FAILURE;
    }

    // Stop on Ctrl-C. No SA_RESTART, so that blocking calls return.
    struct sigaction sigact;
    memset(&sigact, 0, sizeof(sigact));
    sigact.sa_handler = sig_int_handler;
    sigemptyset(&sigact.sa_mask);
    sigaction(SIGINT, &sigact, NULL);
    sigaction(SIGTERM, &sigact, NULL);
    // A send to a client that has gone away gives an error instead.
    signal(SIGPIPE, SIG_IGN);

    // RTL
    int r;
    fd_set readfds;
    socklen_t rlen;
    struct timeval tv = {1,0};
    struct sockaddr_in remote;

    dongle_info_t dongle_info;

    SOCKET listensocket = open_listen_socket(rtl_address, rtl_port);
    if (listensocket < 0)
        return EXIT_FAILURE;

    // ZMQ
    void *context = zmq_ctx_new();

    // Vita49 and ZMQ control. The socket is connected here, well before the
    // first client can send a command.
    void* control = NULL;
    struct vrt_packet pc;

    if (ctrl) {
        control = zmq_socket(context, ZMQ_PUB);
        int linger_ms = 0;
        zmq_setsockopt(control, ZMQ_LINGER, &linger_ms, sizeof linger_ms);
        std::string connect_string = "tcp://" + zmq_address + ":" + std::to_string(ctrl_port);
        if (zmq_connect(control, connect_string.c_str()) != 0) {
            fprintf(stderr, "Failed to connect to %s: %s\n", connect_string.c_str(), zmq_strerror(zmq_errno()));
            return EXIT_FAILURE;
        }

        // Vita49
        vrt_init_packet(&pc);

        /* VRT Configure */
        vrt_init_context_packet(&pc);

        pc.fields.stream_id = 0;

        pc.if_context.has.bandwidth   = false;
        pc.if_context.has.sample_rate = false;
        pc.if_context.has.reference_point_identifier = true;
        pc.if_context.has.if_reference_frequency = false;
        pc.if_context.has.rf_reference_frequency = false;
        pc.if_context.has.if_band_offset = false;
        pc.if_context.has.reference_level = false;
        pc.if_context.has.gain = false;
        pc.if_context.has.timestamp_adjustment = false;
        pc.if_context.has.timestamp_calibration_time = false;
        pc.if_context.has.state_and_event_indicators = true;
        pc.if_context.has.data_packet_payload_format = true;
        pc.if_context.state_and_event_indicators.has.reference_lock = false;
        pc.if_context.state_and_event_indicators.has.calibrated_time = false;
    }

    std::cout << "Press Ctrl + C to stop streaming..." << std::endl;

    // A VRT packet as received, in 32 bit words
    std::vector<uint32_t> buffer(ZMQ_BUFFER_SIZE);

    // Set when --nsamps or --duration has been reached
    bool finished = false;

    while (not stop_signal_called and not finished) {

        printf("listening...\n");
        printf("Use the device argument 'rtl_tcp=%s:%d' in OsmoSDR "
                   "(gr-osmosdr) source\n"
                   "to receive samples and set "
                   "vrt_to_rtl_tcp parameters (frequency, gain, ...).\n",
                   rtl_address.c_str(), rtl_port);

        SOCKET s = -1;

        while (not stop_signal_called) {
            FD_ZERO(&readfds);
            FD_SET(listensocket, &readfds);
            tv.tv_sec = 1;
            tv.tv_usec = 0;
            r = select(listensocket+1, &readfds, NULL, NULL, &tv);
            if (r > 0) {
                rlen = sizeof(remote);
                s = accept(listensocket,(struct sockaddr *)&remote, &rlen);
                if (s >= 0)
                    break;
                if (errno != EINTR and errno != ECONNABORTED and errno != EAGAIN)
                    fprintf(stderr, "Failed to accept a client: %s\n", strerror(errno));
            } else if (r < 0 and errno != EINTR) {
                fprintf(stderr, "Failed to wait for a client: %s\n", strerror(errno));
                stop_signal_called = 1;
            }
        }

        if (s < 0)
            break;

        /* No SO_LINGER with a zero timeout here, as rtl_tcp has: the reset it
           sends on close can get lost when it directly follows a send (seen
           on macOS), and then the client waits forever. A normal close ends
           the stream with a FIN, which the client sees as end of file. */
#ifdef SO_NOSIGPIPE
        r = 1;
        setsockopt(s, SOL_SOCKET, SO_NOSIGPIPE, (char *)&r, sizeof(int));
#endif

        /* The client socket is non-blocking: a slow client must not hold up
           the VRT stream. */
        fcntl(s, F_SETFL, fcntl(s, F_GETFL, 0) | O_NONBLOCK);

        printf("client accepted!\n");

        memset(&dongle_info, 0, sizeof(dongle_info));
        memcpy(&dongle_info.magic, "RTL0", 4);

        // 1 = E4000
        // 5 = RTLSDR_TUNER_R820T
        // 6 = RTLSDR_TUNER_R828D
        dongle_info.tuner_type = htonl(5);
        dongle_info.tuner_gain_count = htonl(R820T_GAIN_COUNT);

        r = send(s, (const char *)&dongle_info, sizeof(dongle_info), SEND_FLAGS);
        if (sizeof(dongle_info) != r)
            printf("failed to send dongle information\n");

        context_type vrt_context;
        init_context(&vrt_context);

        packet_type vrt_packet = {};
        vrt_packet.first_frame = true;

        vrt_packet.channel_filt = 1<<channel;

        // ZMQ. Subscribe only now, so that the client gets current samples.
        void *subscriber = zmq_socket(context, ZMQ_SUB);
        int rc = zmq_setsockopt (subscriber, ZMQ_RCVHWM, &hwm, sizeof hwm);
        std::string connect_string = "tcp://" + zmq_address + ":" + std::to_string(port);
        rc = zmq_connect(subscriber, connect_string.c_str());
        if (rc != 0) {
            fprintf(stderr, "Failed to connect to %s: %s\n", connect_string.c_str(), zmq_strerror(zmq_errno()));
            zmq_close(subscriber);
            close(s);
            break;
        }
        zmq_setsockopt(subscriber, ZMQ_SUBSCRIBE, "", 0);

        // time keeping
        auto start_time = std::chrono::steady_clock::now();
        auto stop_time = start_time + std::chrono::milliseconds(int64_t(1000 * total_time));

        // The packet that is being sent to the client, and how far we got.
        // Only whole packets are ever sent, so I and Q cannot swap.
        std::vector<uint8_t> rtlbuffer;
        size_t rtl_sent = 0;

        unsigned long long num_total_samps = 0;

        // Track time and samps between updating the BW summary
        auto last_update                     = start_time;
        unsigned long long last_update_samps = 0;

        bool first_frame = true;
        bool int_second = int_second_option;
        uint64_t last_fractional_seconds_timestamp = 0;

        // set to true to process data before context
        bool start_rx = false;

        // Commands of the client, which may arrive in pieces
        uint8_t cmd_buffer[64*RTL_TCP_COMMAND_SIZE];
        size_t cmd_len = 0;
        uint32_t freqhi = 0;

        // The 8 bit samples are the 16 bit samples divided by scale, times
        // the gain that the client asks for.
        bool manual_gain = true;
        double client_gain_db = 0;
        float factor = 1.0f/scale;

        auto update_factor = [&]() {
            const double gain_db = manual_gain ? client_gain_db : 0.0;
            factor = (float)(pow(10.0, gain_db/20.0)/scale);
            printf("gain %.1f dB: 8 bit full scale is %.1f dBFS of the VRT stream\n",
                gain_db, -20.0*log10((double)factor*256.0));
        };

        auto set_client_gain = [&](double gain_db) {
            client_gain_db = std::max(-MAX_CLIENT_GAIN_DB, std::min(MAX_CLIENT_GAIN_DB, gain_db));
            manual_gain = true;
            update_factor();
        };

        // Dither for the 8 bit conversion: the difference of two successive
        // random numbers. That has a triangular distribution, and a spectrum
        // that is empty at the centre of the band and rises to the edges.
        dither_rng rng;
        float dither_last_re = rng.next();
        float dither_last_img = rng.next();

        // Samples that did not make it to the client, or not unharmed
        uint64_t dropped_samps = 0, dropped_reported = 0;
        uint64_t clipped_samps = 0, clipped_reported = 0;
        auto last_warning = start_time;

        auto handle_command = [&](uint8_t command, uint32_t param) {
            if (command == SET_FREQUENCY) {
                uint64_t freq64 = ((uint64_t)freqhi << 32) | (uint64_t)param;
                printf("set freq %f MHz\n", freq64 * 1E-6);
                if (ctrl) {
                    const struct vrt_time_ps time_now = vrt_time_now();
                    pc.fields.integer_seconds_timestamp = time_now.seconds;
                    pc.fields.fractional_seconds_timestamp = time_now.frac_ps;

                    pc.if_context.has.rf_reference_frequency = true;
                    pc.if_context.rf_reference_frequency = freq64;

                    uint32_t ctrl_buffer[VRT_DATA_PACKET_SIZE];
                    int32_t rv = vrt_write_packet(&pc, ctrl_buffer, VRT_DATA_PACKET_SIZE, true);
                    if (rv < 0) {
                        fprintf(stderr, "Failed to write packet: %s\n", vrt_string_error(rv));
                    } else
                        zmq_send (control, ctrl_buffer, rv*4, ZMQ_DONTWAIT);
                }
            }
            else if (command == SET_FREQ_HI32) {
                freqhi = param;
            }
            else if (command == SET_GAIN) {
                // in tenths of a dB
                set_client_gain((int32_t)param/10.0);
            }
            else if (command == SET_TUNER_GAIN_BY_INDEX) {
                const int index = std::max(0, std::min(R820T_GAIN_COUNT-1, (int)(int32_t)param));
                set_client_gain(r820t_gains[index]/10.0);
            }
            else if (command == SET_GAIN_MODE) {
                // 1 is manual gain. Automatic gain is the plain scale here.
                manual_gain = (param != 0);
                printf("set gain mode %s\n", manual_gain ? "manual" : "auto");
                update_factor();
            }
            else if (command == SET_IF_STAGE) {
                printf("ignoring IF stage %d gain %.1f dB\n", (int32_t)param >> 16, ((short)(param & 0xffff))/10.0);
            }
            else if (command == SET_SAMPLE_RATE) {
                printf("ignoring sample rate %u Hz, the rate is that of the VRT stream\n", param);
            }
            else {
                printf("ignoring command 0x%02x (parameter %u)\n", command, param);
            }
        };

        /* Send what is left of the packet in rtlbuffer, as far as the client
           takes it. Returns false when the connection is lost. */
        auto send_pending = [&]() {
            while (rtl_sent < rtlbuffer.size()) {
                const ssize_t sent = send(s, (const char*)rtlbuffer.data() + rtl_sent,
                    rtlbuffer.size() - rtl_sent, SEND_FLAGS);
                if (sent > 0)
                    rtl_sent += sent;
                else if (sent < 0 and errno == EINTR)
                    continue;
                else if (sent < 0 and (errno == EAGAIN or errno == EWOULDBLOCK))
                    return true;
                else
                    return false;
            }
            return true;
        };

        while (not stop_signal_called
               and (num_requested_samples > num_total_samps or num_requested_samples == 0)
               and (total_time == 0.0 or std::chrono::steady_clock::now() <= stop_time)) {

            // Wait for a VRT packet, a command of the client, or room to send
            // the rest of a packet.
            const bool send_waiting = rtl_sent < rtlbuffer.size();
            zmq_pollitem_t items[2];
            items[0] = { subscriber, 0, ZMQ_POLLIN, 0 };
            items[1] = { NULL, s, (short)(ZMQ_POLLIN | (send_waiting ? ZMQ_POLLOUT : 0)), 0 };

            if (zmq_poll(items, 2, 100) < 0) {
                if (zmq_errno() == EINTR)
                    continue;
                fprintf(stderr, "Failed to poll: %s\n", zmq_strerror(zmq_errno()));
                break;
            }

            const auto now = std::chrono::steady_clock::now();

            // Commands of the client
            if (items[1].revents & (ZMQ_POLLIN | ZMQ_POLLERR)) {
                const ssize_t received = recv(s, (char*)cmd_buffer + cmd_len, sizeof(cmd_buffer) - cmd_len, 0);
                if (received == 0) {
                    printf("client disconnected\n");
                    break;
                } else if (received < 0) {
                    if (errno != EAGAIN and errno != EWOULDBLOCK and errno != EINTR) {
                        printf("client connection lost: %s\n", strerror(errno));
                        break;
                    }
                } else {
                    cmd_len += received;
                    size_t pos = 0;
                    for (; cmd_len - pos >= RTL_TCP_COMMAND_SIZE; pos += RTL_TCP_COMMAND_SIZE) {
                        uint32_t param;
                        memcpy(&param, cmd_buffer + pos + 1, sizeof(param));
                        handle_command(cmd_buffer[pos], ntohl(param));
                    }
                    // keep the start of a command that is not complete yet
                    memmove(cmd_buffer, cmd_buffer + pos, cmd_len - pos);
                    cmd_len -= pos;
                }
            }

            if (send_waiting and not send_pending()) {
                printf("client connection lost: %s\n", strerror(errno));
                break;
            }

            // Report samples that were lost or clipped, at most once a second.
            if ((dropped_samps != dropped_reported or clipped_samps != clipped_reported)
                    and now - last_warning > std::chrono::seconds(1)) {
                if (dropped_samps != dropped_reported)
                    fprintf(stderr, "Warning: the client is too slow, dropped %llu samples (%llu in total).\n",
                        (unsigned long long)(dropped_samps - dropped_reported),
                        (unsigned long long)dropped_samps);
                if (clipped_samps != clipped_reported)
                    fprintf(stderr, "Warning: %llu samples clipped in the 8 bit conversion, reduce the gain.\n",
                        (unsigned long long)(clipped_samps - clipped_reported));
                dropped_reported = dropped_samps;
                clipped_reported = clipped_samps;
                last_warning = now;
            }

            if (not (items[0].revents & ZMQ_POLLIN))
                continue;

            const size_t buffer_bytes = buffer.size()*sizeof(uint32_t);
            const int len = zmq_recv(subscriber, buffer.data(), buffer_bytes, ZMQ_DONTWAIT);
            if (len < 0)
                continue;
            if ((size_t)len > buffer_bytes) {
                fprintf(stderr, "VRT packet of %d bytes is too large, skipped\n", len);
                continue;
            }
            const uint32_t len_words = len/sizeof(uint32_t);

            if (not vrt_process(buffer.data(), len_words, &vrt_context, &vrt_packet)) {
                printf("Not a Vita49 packet?\n");
                continue;
            }

            if (not start_rx and vrt_packet.context) {
                vrt_print_context(&vrt_context);
                start_rx = true;
                // Possibly do something with context here
                // vrt_context
            }

            if (start_rx and vrt_packet.data) {

                if (vrt_packet.lost_frame and not continue_on_bad_packet) {
                    printf("lost a VRT frame, closing the connection (use --continue to carry on)\n");
                    break;
                }

                if (vrt_packet.offset + vrt_packet.num_rx_samps > len_words) {
                    fprintf(stderr, "VRT packet is shorter than its header says, skipped\n");
                    continue;
                }

                if (int_second) {
                    // check if fractional second has wrapped
                    if (vrt_packet.fractional_seconds_timestamp > last_fractional_seconds_timestamp ) {
                            last_fractional_seconds_timestamp = vrt_packet.fractional_seconds_timestamp;
                            continue;
                    } else {
                        int_second = false;
                        last_update = now;
                        start_time = now;
                        stop_time = start_time + std::chrono::milliseconds(int64_t(1000 * total_time));
                    }
                }

                // Process data here
                // Assumes ci16_le

                if (rtl_sent < rtlbuffer.size()) {
                    // The client has not taken the previous packet yet: drop
                    // this one, so that we do not fall behind the stream.
                    dropped_samps += vrt_packet.num_rx_samps;
                } else {
                    rtlbuffer.resize(2*(size_t)vrt_packet.num_rx_samps);
                    rtl_sent = 0;

                    for (uint32_t i = 0; i < vrt_packet.num_rx_samps; i++) {

                        int16_t re;
                        memcpy(&re, (char*)&buffer[vrt_packet.offset+i], 2);
                        int16_t img;
                        memcpy(&img, (char*)&buffer[vrt_packet.offset+i]+2, 2);

                        float dither_re = 0.0f, dither_img = 0.0f;
                        if (dither) {
                            const float random_re = rng.next();
                            const float random_img = rng.next();
                            dither_re = random_re - dither_last_re;
                            dither_img = random_img - dither_last_img;
                            dither_last_re = random_re;
                            dither_last_img = random_img;
                        }

                        bool clipped = false;
                        rtlbuffer[i*2]   = to_rtl_u8(re, factor, dither_re, &clipped);
                        rtlbuffer[i*2+1] = to_rtl_u8(img, factor, dither_img, &clipped);
                        if (clipped)
                            clipped_samps++;
                    }

                    if (not send_pending()) {
                        printf("client connection lost: %s\n", strerror(errno));
                        break;
                    }
                }

                num_total_samps += vrt_packet.num_rx_samps;

                if (start_rx and first_frame) {
                    std::cout << boost::format(
                                     "  First frame: %u samples, %u full secs, %.09f frac secs")
                                     % vrt_packet.num_rx_samps
                                     % vrt_packet.integer_seconds_timestamp
                                     % ((double)vrt_packet.fractional_seconds_timestamp/1e12)
                              << std::endl;
                    first_frame = false;
                }
            }

            if (progress) {
                if (vrt_packet.data)
                    last_update_samps += vrt_packet.num_rx_samps;
                const auto time_since_last_update = now - last_update;
                if (vrt_packet.data and vrt_packet.num_rx_samps > 0
                        and time_since_last_update > std::chrono::seconds(1)) {
                    const double time_since_last_update_s =
                        std::chrono::duration<double>(time_since_last_update).count();
                    const double rate = double(last_update_samps) / time_since_last_update_s;
                    std::cout << "\t" << (rate / 1e6) << " Msps, ";

                    last_update_samps = 0;
                    last_update       = now;

                    float sum_i = 0;
                    uint32_t clip_i = 0;

                    double datatype_max = 32768.;

                    for (uint32_t i=0; i<vrt_packet.num_rx_samps; i++ ) {
                        auto sample_i = get_abs_val((std::complex<int16_t>)buffer[vrt_packet.offset+i]);
                        sum_i += sample_i;
                        if (sample_i > datatype_max*0.99)
                            clip_i++;
                    }
                    sum_i = sum_i/vrt_packet.num_rx_samps;
                    std::cout << boost::format("%.0f") % (100.0*log2(sum_i)/log2(datatype_max)) << "% I (";
                    std::cout << boost::format("%.0f") % ceil(log2(sum_i)+1) << " of ";
                    std::cout << (int)ceil(log2(datatype_max)+1) << " bits), ";
                    std::cout << "" << boost::format("%.0f") % (100.0*clip_i/vrt_packet.num_rx_samps) << "% I clip, ";
                    std::cout << std::endl;

                }
            }
        }

        // Reached --nsamps or --duration: we are done, do not wait for another client.
        if ((num_requested_samples != 0 and num_total_samps >= num_requested_samples)
                or (total_time != 0.0 and std::chrono::steady_clock::now() > stop_time))
            finished = true;

        // Close the connection, so that the client knows the stream has ended.
        close(s);
        zmq_close(subscriber);
    }

    close(listensocket);
    if (control != NULL)
        zmq_close(control);
    zmq_ctx_destroy(context);

    printf("Done\n");

    fflush(stdout);

    return 0;

}
