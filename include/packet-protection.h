//
// Copyright 2026 by Thomas Telkamp
//
// SPDX-License-Identifier: MIT
//
// Packet protection of the RT Logic SpectralNet: forward error correction
// for VITA 49 data packets over UDP. Not from documentation, but worked out
// from what a SpectralNet sends.
//
// Every data packet gets a 12-byte header (big-endian):
//
//   byte  0      7 in the upper four bits; the lower four were 0
//   bytes 1-3    sequence number, also counts the parity packets. Possibly
//                28 bits, with the lower half of byte 0
//   bytes 4-5    block number
//   byte  6      row: 0 to R-1 for data, R for parity
//   byte  7      column: 0 to C-1
//   byte  8      R, data rows per block (20)
//   byte  9      C, columns (2)
//   bytes 10-11  payload length, but 0 in the first row: it looks like the
//                length of the parity so far
//
// followed by the complete VITA 49 packet. Packets are sent row by row. The
// parity packet of a column is the XOR of its R data packets, so one lost
// packet per column and block can be repaired. Context packets are sent
// without the header and are not protected.
//
// The top bit of the Stream ID is set in the data and context packets of a
// protected stream. A SpectralNet needs it to receive one: without it, it
// takes the data but the spectrum shows spurious peaks.

#ifndef _PACKET_PROTECTION_H
#define _PACKET_PROTECTION_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <utility>
#include <vector>

#define PACKET_PROTECTION_HEADER_BYTES 12

/* Set in the Stream ID of a protected stream */
#define PACKET_PROTECTION_STREAM_ID 0x80000000u

/* The only block size seen */
#define PACKET_PROTECTION_ROWS 20
#define PACKET_PROTECTION_COLS 2

/* True if a UDP payload is a data packet with packet protection. VITA 49.0 has
 * no packet type 7, and DIFI packets of that type have a 0 in byte 8, the first
 * byte of their Class ID. */
inline bool packet_protection_detect(const uint8_t* b, size_t len) {
    if (len < PACKET_PROTECTION_HEADER_BYTES + 4 or b[0] >> 4 != 7)
        return false;
    const uint8_t row = b[6], col = b[7], rows = b[8], cols = b[9];
    if (rows == 0 or cols == 0 or col >= cols)
        return false;
    /* A data packet contains a whole VITA 49 packet, which starts with its size */
    const uint8_t* in = b + PACKET_PROTECTION_HEADER_BYTES;
    const size_t   n  = len - PACKET_PROTECTION_HEADER_BYTES;
    if (row < rows)
        return (size_t)(in[2] << 8 | in[3]) * 4 == n;
    return (size_t)(b[10] << 8 | b[11]) == n;
}

/* Adds packet protection to VITA 49 data packets, and gives the UDP payloads to
 * send. Context packets are sent without it. */
class packet_protection_encoder {
public:
    using output_type = std::function<void(const uint8_t*, size_t)>;

    explicit packet_protection_encoder(output_type output, uint32_t sequence = 0, uint16_t block = 0)
        : output(std::move(output)), sequence(sequence), block(block), parity(PACKET_PROTECTION_COLS) {}

    uint64_t n_parity = 0; // parity packets sent

    void data_packet(const uint8_t* b, size_t len) {
        std::vector<uint8_t>& sum = parity[index % PACKET_PROTECTION_COLS];
        send(b, len, sum.size());
        if (sum.size() < len)
            sum.resize(len, 0); // a shorter packet counts as padded with zeros
        for (size_t i = 0; i < len; i++)
            sum[i] ^= b[i];
        if (index < PACKET_PROTECTION_ROWS * PACKET_PROTECTION_COLS)
            return;
        for (std::vector<uint8_t>& p : parity) {
            send(p.data(), p.size(), p.size());
            n_parity++;
            p.clear();
        }
        index = 0;
        block++;
    }

private:
    output_type                       output;
    uint32_t                          sequence;
    uint16_t                          block;
    size_t                            index = 0; // of the next packet in the block
    std::vector<std::vector<uint8_t>> parity;    // of each column
    std::vector<uint8_t>              buffer;

    void send(const uint8_t* b, size_t len, size_t length_field) {
        const uint8_t header[PACKET_PROTECTION_HEADER_BYTES] = {
            0x70,
            (uint8_t)(sequence >> 16),
            (uint8_t)(sequence >> 8),
            (uint8_t)sequence,
            (uint8_t)(block >> 8),
            (uint8_t)block,
            (uint8_t)(index / PACKET_PROTECTION_COLS),
            (uint8_t)(index % PACKET_PROTECTION_COLS),
            PACKET_PROTECTION_ROWS,
            PACKET_PROTECTION_COLS,
            (uint8_t)(length_field >> 8),
            (uint8_t)length_field,
        };
        buffer.assign(header, header + sizeof header);
        buffer.insert(buffer.end(), b, b + len);
        output(buffer.data(), buffer.size());
        sequence++;
        index++;
    }
};

/* Takes the packets of one sender and gives the VITA 49 packets back in order.
 * Nothing is delayed until a packet is missing. The packets after it are then
 * held until it is repaired, arrives late, or can no longer be repaired. */
class packet_protection {
public:
    using output_type = std::function<void(const uint8_t*, size_t)>;

    explicit packet_protection(output_type output) : output(std::move(output)) {}

    unsigned rows = 0, cols = 0; // of the last packet
    uint64_t n_repaired = 0;     // missing packets that were repaired
    uint64_t n_missing  = 0;     // missing packets that could not be repaired
    uint64_t n_unused   = 0;     // packets that came too late, or twice
    uint64_t n_unknown  = 0;     // parity packets of an unknown kind

    /* A packet for which packet_protection_detect() is true */
    void protected_packet(const uint8_t* b, size_t len) {
        const uint16_t number = (uint16_t)(b[4] << 8 | b[5]);
        const size_t   row = b[6], col = b[7];
        if (not blocks.empty() and (b[8] != rows or b[9] != cols))
            flush();
        rows = b[8];
        cols = b[9];
        if (row > rows) {
            n_unknown++;
            return;
        }
        const size_t index = row * cols + col;

        block* to = nullptr;
        if (not blocks.empty()) {
            const int ahead = (int16_t)(uint16_t)(number - blocks.back().number);
            if (ahead > 0) {
                n_missing += (uint64_t)(ahead - 1) * rows * cols;
                to = add_block(number, 0);
            } else if (ahead < -RESTART_BLOCKS) {
                flush(); // the sender started again
            } else {
                for (block& b : blocks)
                    if (b.number == number)
                        to = &b;
                if (not to) {
                    if (row < rows)
                        n_unused++;
                    return;
                }
            }
        }
        // Packets from before the first one received are not missing
        if (not to)
            to = add_block(number, std::min(index, data_packets()));

        std::vector<uint8_t>& slot = to->packets[index];
        if (not slot.empty() or index < to->next) {
            n_unused++;
            return;
        }
        slot.assign(b + PACKET_PROTECTION_HEADER_BYTES, b + len);
        to->received++;
        to->end = std::max(to->end, index + 1);
        advance();
    }

    /* Any other packet, such as context: stays in its place between the data packets */
    void other_packet(const uint8_t* b, size_t len) {
        if (blocks.empty() or (blocks.size() == 1 and blocks.front().end <= blocks.front().next))
            output(b, len);
        else {
            blocks.back().others.emplace_back(blocks.back().end, std::vector<uint8_t>(b, b + len));
            // So many that the sender must have stopped protecting its packets
            if (blocks.back().others.size() > MAX_OTHERS)
                flush();
        }
    }

    /* Give everything that is still held, for the end of the stream */
    void flush() {
        while (not blocks.empty())
            finish_block();
    }

private:
    struct block {
        uint16_t                                             number;
        size_t                                               next;         // first data packet not given yet
        size_t                                               end      = 0; // one past the last packet received
        size_t                                               received = 0;
        std::vector<std::vector<uint8_t>>                    packets;      // by row and column, parity last
        std::vector<std::pair<size_t, std::vector<uint8_t>>> others;       // each goes before this data packet
    };

    static constexpr int    RESTART_BLOCKS = 8;  // further back than this is not a late packet
    static constexpr size_t MAX_OTHERS     = 50; // held between protected packets

    std::deque<block> blocks; // oldest first
    output_type       output;

    size_t data_packets() const { return (size_t)rows * cols; }

    block* add_block(uint16_t number, size_t next) {
        blocks.emplace_back();
        blocks.back().number = number;
        blocks.back().next   = next;
        blocks.back().packets.resize(((size_t)rows + 1) * cols);
        return &blocks.back();
    }

    // Rebuild a data packet from the parity and the other packets in its column
    bool repair(block& b, size_t index) {
        const size_t         col = index % cols;
        std::vector<uint8_t> sum = b.packets[(size_t)rows * cols + col];
        if (sum.empty())
            return false;
        for (size_t i = col; i < data_packets(); i += cols) {
            if (i == index)
                continue;
            const std::vector<uint8_t>& p = b.packets[i];
            if (p.empty())
                return false;
            for (size_t k = 0; k < std::min(p.size(), sum.size()); k++)
                sum[k] ^= p[k];
        }
        const size_t size = sum.size() >= 4 ? (size_t)(sum[2] << 8 | sum[3]) * 4 : 0;
        if (size == 0 or size > sum.size())
            return false;
        sum.resize(size);
        b.packets[index] = std::move(sum);
        n_repaired++;
        return true;
    }

    void give_others(block& b, size_t before) {
        size_t n = 0;
        while (n < b.others.size() and b.others[n].first <= before) {
            output(b.others[n].second.data(), b.others[n].second.size());
            n++;
        }
        b.others.erase(b.others.begin(), b.others.begin() + (ptrdiff_t)n);
    }

    // Give the next data packets of a block, up to one that is missing
    void give_packets(block& b) {
        for (; b.next < data_packets(); b.next++) {
            if (b.packets[b.next].empty() and (b.end <= b.next or not repair(b, b.next)))
                break;
            give_others(b, b.next);
            output(b.packets[b.next].data(), b.packets[b.next].size());
        }
        give_others(b, b.next);
    }

    // Give what there is of the oldest block and remove it
    void finish_block() {
        block& b = blocks.front();
        for (give_packets(b); b.next < data_packets(); give_packets(b)) {
            // At the end of the stream, the rest of the block was never sent
            if (blocks.size() > 1 or b.next < b.end)
                n_missing++;
            b.next++;
        }
        give_others(b, SIZE_MAX);
        blocks.pop_front();
    }

    void advance() {
        while (not blocks.empty()) {
            give_packets(blocks.front());
            if (blocks.size() == 1)
                break;
            // Two rows into the next block, what is still missing is not just late
            if (blocks.front().next < data_packets() and blocks.size() == 2 and
                blocks.back().received < 2 * (size_t)cols)
                break;
            finish_block();
        }
    }
};

#endif
