#ifndef HASH_INDEX_H
#define HASH_INDEX_H

#include <stdlib.h>
#include "common.h"

// Maps a 30-bit k-mer hash to a non-zero uint32 value; 0 means absent.
//
// It behaves exactly like a zero-initialized uint32 array of 2^30 elements (4 GB),
// but its size follows the number of stored hashes (open addressing, load <= 0.5).
// If the compact form would not be smaller than the plain array, the plain array is used.
class HashIndex {
public:
    static const int HASH_BITS = 30;

    HashIndex();
    ~HashIndex();

    inline uint32 get(uint32 hash) const {
        if(mDense)
            return mDense[hash];
        return mSlots[find(hash)].value;
    }
    // hash must be < 2^HASH_BITS, value must not be 0
    void set(uint32 hash, uint32 value);
    size_t memoryBytes() const;

private:
    struct Slot {
        uint32 hash;
        uint32 value;
    };

    HashIndex(const HashIndex&);
    HashIndex& operator=(const HashIndex&);

    // position of this hash, or of the empty slot where it should be stored
    inline size_t find(uint32 hash) const {
        size_t mask = ((size_t)1 << mSlotBits) - 1;
        size_t pos = (uint32)(hash * 2654435769u) >> (32 - mSlotBits);
        while(mSlots[pos].value != 0 && mSlots[pos].hash != hash)
            pos = (pos + 1) & mask;
        return pos;
    }
    void grow();

private:
    Slot* mSlots;
    uint32* mDense;
    int mSlotBits;
    size_t mUsed;
};

#endif
