# vrt-iq-tools

vrt-iq-tools is a collection of programs used for streaming IQ data using (a slightly modified variant of) [libvrt](https://github.com/ember91/libvrt), which in turn implements part of the [ANSI/VITA 49.0 Radio Transport](https://www.vita.com/resources/Documents/Articles/IEEE%20CAS%20Mag%202012.pdf) (VRT) standard. Most of the tools use VRT streams over ZMQ sockets.

## Installation

### Dependencies

This package needs much of libboost, libzmq, libfftw3 and libfftw3f. On a clean Ubuntu 24.04 system, these can be installed with:


```bash
apt install libboost-chrono-dev libboost-date-time-dev libboost-filesystem-dev libboost-program-options-dev libboost-system-dev libboost-thread-dev libzmq3-dev libfftw3-dev libfftw3-single3
```

Optional dependencies:

* `librtlsdr-dev` for RTL-SDR support
* `libuhd-dev` for UHD (USRP) support
* `libiio-dev` and `libad9361-dev` for IIO (PLUTO) support
* The Epiq Sidekiq SDK for Sidekiq support (aarch64 only). CMake looks for it in `/opt/sidekiq_sdk_current`, `~/sidekiq_sdk_current` or `SIDEKIQ_DIR`; with the Makefile use `make sidekiq SIDEKIQ_SDK=<path>`
* `gnuradio-dev` for gnuradio support (`vrt_to_gnuradio`)
* `nvidia-cuda-toolkit-gcc` for GPU acceleration of some tools
* `libpsrdada` for DADA support, see [installation instructions](https://psrdada.sourceforge.net/download.shtml)

### Compilation

```bash
git clone https://github.com/tftelkamp/vrt-iq-tools
cd vrt-iq-tools
mkdir build
cd build
cmake ..
make install -j
```

Alternatively, the project can be built with the Makefile. To do that, edit the Makefile to your liking before compiling (`make -j && make install`). Some features (like SoapySDR support) are not available when built with the Makefile.

## Usage

### Creating a VRT stream from an SDR or file:

* `usrp_to_vrt`: Create VRT stream from an [Ettus USRP](https://www.ettus.com/products/) SDR device (e.g. B210). Also supports transmit. With `--pps` the context packets carry the LO error measured against the PPS (RF reference frequency offset, in Hz).
* `rfspace_to_vrt`: Create VRT stream from [RFSpace](http://www.rfspace.com) SDR device.
* `rtlsdr_to_vrt`: Create VRT stream from [RTL-SDR](https://www.rtl-sdr.com/) device.
* `airspy_to_vrt`: Create VRT stream from [Airspy R2 and mini](https://airspy.com/airspy-r2/) device.
* `airspyhf_to_vrt`: Create VRT stream from [Airspy HF+](https://airspy.com/airspy-hf-plus/) device.
* `iio_to_vrt`: Create VRT stream from an IIO device, such as the [ADALM-PLUTO](https://www.analog.com/en/resources/evaluation-hardware-and-software/evaluation-boards-kits/adalm-pluto.html).
* `sidekiq_to_vrt`: Create VRT stream from an [Epiq Sidekiq](https://epiqsolutions.com) SDR (mPCIe, M.2). With `--pps` the clock is synchronized to an external PPS (e.g. from GPS), and with `--pps-track` the timestamps follow the PPS edges. The LO error measured against the PPS is sent in the context packets (RF reference frequency offset, in Hz).
* `sigmf_to_vrt`: Create VRT stream from [SigMF](https://sigmf.org) recording, or with `--vrt` from a VRT recording.
* `vita49_to_vrt`: Convert a VITA 49.0 stream from another device, received over UDP, into a VRT stream. Unpacks signed fixed-point complex samples of 4 to 12 bits (any size from 1 to 16 bits works), link- or processing-efficient packed, to 16-bit ci16_le, MSB-aligned so the Reference Level still holds, and repackets them into packets of 10000 samples. Context (frequency, rate, bandwidth, gain, reference level, and the AGC, spectral inversion, over-range and sample loss indicators) is taken from the incoming context packets. DIFI streams are recognized by their OUI, with real-time or sample-count timestamps (packet classes 0x0000 to 0x0003); DIFI version, flow control and link establishment packets are ignored. With the packet protection of an RT Logic SpectralNet, lost packets are repaired. Timestamps may deviate by 2 us before it is taken as a gap (`--timestamp-tolerance`), since some devices have a coarse clock. For a source without usable timestamps, `--ignore-timestamps` starts at the host clock and counts samples. `--zero-fill` replaces lost samples by zeros and sets the sample loss indicator, so the output has no gaps.
* `play_vrt`: Create VRT stream from [SigMF](https://sigmf.org) recording, intended for transmitting.

### Clients:

* `vrt_to_sigmf`: Store IQ and metadata as [SigMF](https://sigmf.org) recording, or with `--vrt` as raw VRT. A measured RF frequency offset in the stream is stored as `vrt:rf_frequency_offset` (Hz), and `sigmf_to_vrt` plays it back.
* `vrt_spectrum`: Create spectra, store in CSV or ECSV format (compatible with [Astropy](https://astropy.org)). With `--gnuplot`, output can be piped to Gnuplot. With `--fftmax` you can show only the frequency of the bin with the maximum. Used for Doppler tracking. Options `--two` and `--four` to square and double square the signal before making a spectrum.
* `vrt_to_filterbank`: Create spectra, store in [sigproc](https://sigproc.sourceforge.net/) filterbank format.
* `vrt_rffft`: Create spectra and store in [STRF](https://github.com/cbassa/strf) format.
* `vrt_pulsar`: Channelize, dedisperse and fold pulsar data.
* `vrt_tuner`: Extract a sub-band from a VRT stream.
* `vrt_channelizer`: Polyphase Channelizer, extracts all sub-bands from a VRT stream.
* `vrt_merge`: Merges two VRT streams into a single synchronized stream with two channels. Requires equal timestamps in the streams, or, with `--tolerance <samples>`, timestamps that agree to within that many sample periods (`--tolerance 1` merges streams aligned to within one sample).
* `vrt_hybrid`: Software hybrid coupler. Coherently combines the two channels of a VRT stream with a given phase angle, after equalizing their amplitudes. For example creates RHCP and LHCP from H and V channels.
* `vrt_quantize`: 1-bit quantization of a VRT stream.
* `vrt_correlate`: Create cross-spectrum of two channels.

### GPU Clients:

* `vrt_gpu_fftmax`: Create spectra, store only the frequency of the bin with the maximum. Used for Doppler tracking.
* `vrt_gpu_channelizer`: Polyphase GPU Channelizer, extracts all sub-bands from a VRT stream.

### Converting to other stream types:
* `vrt_to_stdout`: Stream IQ to standard output. Useful for streaming to [PhantomSDR](https://github.com/PhantomSDR/PhantomSDR).
* `vrt_to_rtl_tcp`: Stream as 8-bit RTL-TCP stream.
* `vrt_to_gnuradio`: Stream IQ to ZeroMQ socket to be used in [GNURadio](https://www.gnuradio.org).
* `vrt_to_fifo`: Write IQ to a fifo buffer.
* `vrt_to_udp`: Stream IQ as fc32 UDP packets.
* `vrt_to_dada`: Stream to a [psrdada](https://psrdada.sourceforge.net/) ring buffer, to be used with pulsar software such as [dspsr](https://dspsr.sourceforge.net/).
* `vrt_to_vita49`: Send a channel as a standard VITA 49.0 stream over UDP, the reverse of `vita49_to_vrt`. Reduces the 16-bit samples to 1 to 16 bits per component (`--bits`, with optional `--gain`), packs them big-endian (link- or processing-efficient), and splits them into packets that fit the MTU. The reported bandwidth is limited to the sample rate (`--bandwidth` sets it), and `--rf-freq` relabels the RF frequency. Packets are spread evenly in time, unless `--no-pace` is given. Stream ID, Class ID, timestamp type and trailer are configurable; `--profile spectralnet` matches the format of an RT Logic SpectralNet appliance. `--packet-protection` adds the packet protection of that appliance and sets the top bit of the Stream ID, so the appliance or `vita49_to_vrt` can repair lost packets. `--profile difi` sends a DIFI 1.3 (IEEE-ISTO Std 4900) Basic Data Plane stream (Information Class 0x0000, 4 to 16 bits): the context packet has exactly the DIFI fields, in whole Hz, without gain, temperature and RF frequency offset. DIFI requires a Reference Level, which most sources do not measure; set it with `--reference-level`.
* `vrt_to_vdif`: Write a single channel as [VDIF](https://vlbi.org/vlbi-standards/vdif/) data frames, for VLBI correlators such as [DiFX](https://www.atnf.csiro.au/vlbi/dokuwiki/doku.php/difx/start). Supports the 1- and 2-bit streams of `vrt_quantize` as well as 16-bit streams. VRT metadata that has no place in a VDIF header is written to a `.vdif-meta` file.
* `vrt_soapy`: Make existing VRT instances (on localhost, on standard ports) available as [Soapy](https://github.com/pothosware/SoapySDR) devices.

### Miscellaneous:
* `vrt_metadata`: Print metadata of a VRT stream. `--freq-offset` adds the measured RF frequency offset as a column.
* `vrt_forwarder`: Forward ZMQ stream.
* `vrt_to_void`: Template for new clients and connection testing.
* `control_vrt`: Control devices, e.g. to set gain or frequency.

## Contributing

Contributing patches can be done by opening pull requests.
You can verify the linting of your patches using `pre-commit`.

To run all checks you run `pre-commit run -a`

For individual checks and their details see .pre-commit-config.yaml

### Testing

This project also includes unit tests, to compile and run these set
CMake option `-DVRT_IQ_TOOLS_TESTING=ON`.

Next you can use `ctest` to run these.

```sh
mkdir build
cmake -B build -DVRT_IQ_TOOLS_TESTING=ON .
cmake --build build -- -j $(nproc)
ctest --test-dir build/tests
```

### Dependencies

Among `pre-commit` there are several additional dependencies used
when contributing. Most of these are used in testing.

* `pre-commit`: Tool to organize checks such as linting and unit tests
* `Catch2`: Unit testing framework
* `mimicpp`: Mocking framework

## License

[MIT](https://choosealicense.com/licenses/mit/)
