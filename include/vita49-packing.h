/* Pack and unpack the payload of a VITA 49.0 IF data packet.
 *
 * Handles signed fixed-point data items of 1 to 16 bits per I or Q component,
 * in Item Packing Fields of up to 32 bits, with link-efficient or
 * processing-efficient packing (VITA 49.0 section 6.1.6).
 *
 * vrt-iq-tools carries 16-bit samples. Unpacking places each data item in the
 * most significant bits of the 16-bit value and zero fills the low bits;
 * packing keeps the most significant bits. A Unit-Scale Sinusoid then stays a
 * Unit-Scale Sinusoid, so the conversion has a digital gain of 0 dB and the
 * Reference Level still holds (VITA 49.0 Appendix B.7).
 */

#ifndef _VITA49_PACKING_H
#define _VITA49_PACKING_H

#include <cstddef>
#include <cmath>
#include <cstdint>
#include <cstring>

struct vita49_layout {
    bool     link_efficient; /* true: fields wrap across 32-bit words */
    unsigned field_bits;     /* Item Packing Field size, 1..32 */
    unsigned item_bits;      /* Data Item size, 1..16, left-justified in the field */
};

/* Check a layout before using it. Returns nullptr if it is supported, or a
 * description of what is not. */
inline const char* vita49_layout_problem(const struct vita49_layout& l) {
    if (l.item_bits < 1 or l.item_bits > 16)
        return "data item size must be 1 to 16 bits";
    if (l.field_bits > 32)
        return "item packing fields larger than 32 bits are not supported";
    if (l.field_bits < l.item_bits)
        return "item packing field is smaller than the data item";
    return nullptr;
}

/* Number of Item Packing Fields in a payload of 'words' 32-bit words of which
 * the last 'pad_bits' bits are padding (the Pad Bit Count, VITA 49.0 Rule
 * 6.1.6-3; 0 when the sender does not report it). */
inline size_t vita49_item_count(size_t words, unsigned pad_bits, const struct vita49_layout& l) {
    const size_t used_bits = words * 32 - (pad_bits < words * 32 ? pad_bits : words * 32);
    if (l.link_efficient)
        return used_bits / l.field_bits;
    const size_t per_word = 32 / l.field_bits;
    const size_t partial  = (used_bits % 32) / l.field_bits;
    return (used_bits / 32) * per_word + (partial < per_word ? partial : per_word);
}

/* Read 'n' (1..32) bits starting at bit 'pos' of a big-endian bit stream of
 * 'nbytes' bytes. Bits past the end read as zero. */
inline uint32_t vita49_get_bits(const uint8_t* p, size_t nbytes, size_t pos, unsigned n) {
    size_t   byte = pos >> 3;
    unsigned skip = (unsigned)(pos & 7);
    uint64_t acc  = 0;
    for (unsigned k = 0; k < 5; k++)
        acc = (acc << 8) | (byte + k < nbytes ? p[byte + k] : 0);
    /* acc holds 40 bits; the wanted field starts 'skip' bits in */
    return (uint32_t)((acc >> (40 - skip - n)) & ((n == 32) ? 0xFFFFFFFFULL : ((1ULL << n) - 1)));
}

/* Unpack up to 'max_items' data items (I and Q components alternate) from a
 * payload of 'words' big-endian 32-bit words into 'out', MSB-aligned. Returns
 * the number of items written. */
inline size_t vita49_unpack_items(const void* payload, size_t words, unsigned pad_bits,
                                  const struct vita49_layout& l, int16_t* out, size_t max_items) {
    const uint8_t* p      = (const uint8_t*)payload;
    const size_t   nbytes = words * 4;
    size_t         n      = vita49_item_count(words, pad_bits, l);
    if (n > max_items)
        n = max_items;

    const unsigned drop     = l.field_bits - l.item_bits; /* unused bits and tags, right of the item */
    const unsigned shift    = 16 - l.item_bits;
    const size_t   per_word = 32 / l.field_bits;

    for (size_t i = 0; i < n; i++) {
        size_t pos;
        if (l.link_efficient)
            pos = i * l.field_bits;
        else
            pos = (i / per_word) * 32 + (i % per_word) * l.field_bits;
        uint32_t item = vita49_get_bits(p, nbytes, pos, l.field_bits) >> drop;
        out[i]        = (int16_t)(uint16_t)(item << shift);
    }
    return n;
}

/* Store one complex sample as ci16_le: I then Q, each a little-endian int16. */
inline void vita49_put_ci16_le(uint8_t* dst, int16_t i, int16_t q) {
    dst[0] = (uint8_t)((uint16_t)i & 0xFF);
    dst[1] = (uint8_t)((uint16_t)i >> 8);
    dst[2] = (uint8_t)((uint16_t)q & 0xFF);
    dst[3] = (uint8_t)((uint16_t)q >> 8);
}

/* Pad Bit Count of a data packet: bits 31..27 of the first Class ID word.
 * 'words' is the raw big-endian packet. Returns 0 if there is no Class ID. */
inline unsigned vita49_pad_bit_count(const uint8_t* packet, size_t nbytes) {
    if (nbytes < 4)
        return 0;
    const unsigned type     = packet[0] >> 4;
    const bool     has_cid  = packet[0] & 0x08;
    const size_t   cid_word = (type == 1 or type >= 3) ? 2 : 1; /* after the Stream ID, if any */
    if (not has_cid or nbytes < (cid_word + 1) * 4)
        return 0;
    return packet[cid_word * 4] >> 3;
}

/* Clear the Pad Bit Count so libvrt, which treats those bits as reserved,
 * accepts the packet. */
inline void vita49_clear_pad_bit_count(uint8_t* packet, size_t nbytes) {
    if (nbytes < 4)
        return;
    const unsigned type     = packet[0] >> 4;
    const bool     has_cid  = packet[0] & 0x08;
    const size_t   cid_word = (type == 1 or type >= 3) ? 2 : 1;
    if (has_cid and nbytes >= (cid_word + 1) * 4)
        packet[cid_word * 4] &= 0x07;
}

/* Number of 32-bit words for 'n_items' Item Packing Fields, and the Pad Bit
 * Count that goes with it (VITA 49.0 Rule 6.1.6-3). The inverse of
 * vita49_item_count(). */
inline size_t vita49_words_for(size_t n_items, const struct vita49_layout& l, unsigned* pad_bits) {
    size_t words, used_bits;
    if (l.link_efficient) {
        used_bits = n_items * l.field_bits;
        words     = (used_bits + 31) / 32;
    } else {
        const size_t per_word = 32 / l.field_bits;
        words                 = (n_items + per_word - 1) / per_word;
        const size_t last     = n_items % per_word ? n_items % per_word : per_word;
        /* The pad is everything after the last item, including the bits each
         * processing-efficient word leaves unused */
        used_bits = words ? (words - 1) * 32 + last * l.field_bits : 0;
    }
    if (pad_bits)
        *pad_bits = (unsigned)(words * 32 - used_bits);
    return words;
}

/* Write the low 'n' (1..32) bits of 'v' at bit 'pos' of a big-endian bit
 * stream. The destination bits must be zero. */
inline void vita49_put_bits(uint8_t* p, size_t nbytes, size_t pos, unsigned n, uint32_t v) {
    size_t   byte = pos >> 3;
    unsigned skip = (unsigned)(pos & 7);
    uint64_t acc  = ((uint64_t)v & ((n == 32) ? 0xFFFFFFFFULL : ((1ULL << n) - 1))) << (40 - skip - n);
    for (unsigned k = 0; k < 5; k++)
        if (byte + k < nbytes)
            p[byte + k] |= (uint8_t)(acc >> (32 - 8 * k));
}

/* Pack 'n_items' data items (I and Q components alternate), each given as a
 * signed value of l.item_bits bits, into big-endian 32-bit words. Unused bits
 * and tags are zero. Returns the number of words written, or 0 if 'out' is too
 * small. */
inline size_t vita49_pack_items(const int32_t* items, size_t n_items, const struct vita49_layout& l, void* out,
                                size_t out_words, unsigned* pad_bits) {
    const size_t words = vita49_words_for(n_items, l, pad_bits);
    if (words > out_words)
        return 0;
    uint8_t* p = (uint8_t*)out;
    memset(p, 0, words * 4);
    const unsigned drop     = l.field_bits - l.item_bits;
    const uint32_t mask     = (1u << l.item_bits) - 1;
    const size_t   per_word = 32 / l.field_bits;
    for (size_t i = 0; i < n_items; i++) {
        size_t pos;
        if (l.link_efficient)
            pos = i * l.field_bits;
        else
            pos = (i / per_word) * 32 + (i % per_word) * l.field_bits;
        vita49_put_bits(p, words * 4, pos, l.field_bits, ((uint32_t)items[i] & mask) << drop);
    }
    return words;
}

/* Reduce a 16-bit component to 'bits' bits after a linear 'gain', rounding to
 * nearest or truncating toward minus infinity, and saturating at full scale.
 * With gain 1 and 16 bits the value is unchanged. Sets *clipped if it
 * saturated. */
inline int32_t vita49_reduce(int16_t v, unsigned bits, double gain, bool round, bool* clipped) {
    const double  scaled = (double)v * gain / (double)(1 << (16 - bits));
    const double  q      = round ? std::nearbyint(scaled) : std::floor(scaled);
    const int32_t hi     = (1 << (bits - 1)) - 1, lo = -(1 << (bits - 1));
    if (q > hi) {
        *clipped = true;
        return hi;
    }
    if (q < lo) {
        *clipped = true;
        return lo;
    }
    return (int32_t)q;
}

/* Read one complex sample stored as ci16_le. */
inline void vita49_get_ci16_le(const uint8_t* src, int16_t* i, int16_t* q) {
    *i = (int16_t)(uint16_t)(src[0] | (src[1] << 8));
    *q = (int16_t)(uint16_t)(src[2] | (src[3] << 8));
}

/* Set the Pad Bit Count in the Class ID of a written data packet. */
inline void vita49_set_pad_bit_count(uint8_t* packet, size_t nbytes, unsigned pad_bits) {
    vita49_clear_pad_bit_count(packet, nbytes);
    const unsigned type     = packet[0] >> 4;
    const bool     has_cid  = packet[0] & 0x08;
    const size_t   cid_word = (type == 1 or type >= 3) ? 2 : 1;
    if (has_cid and nbytes >= (cid_word + 1) * 4)
        packet[cid_word * 4] |= (uint8_t)((pad_bits & 0x1F) << 3);
}

#endif
