#include "hashindex.h"
#include "util.h"

// a table of 2^29 slots of 8 bytes is as large as the plain array
#ifndef HASH_INDEX_DENSE_BITS
#define HASH_INDEX_DENSE_BITS 29
#endif

static void* allocZeroed(size_t count, size_t size) {
    void* data = calloc(count, size);
    if(data == NULL)
        error_exit("Failed to allocate " + to_string(count * size / (1024*1024)) + " MB for the k-mer index");
    return data;
}

HashIndex::HashIndex() {
    mSlotBits = 16;
    mUsed = 0;
    mDense = NULL;
    mSlots = (Slot*)allocZeroed((size_t)1 << mSlotBits, sizeof(Slot));
}

HashIndex::~HashIndex() {
    free(mSlots);
    free(mDense);
}

void HashIndex::set(uint32 hash, uint32 value) {
    if(!mDense) {
        size_t pos = find(hash);
        if(mSlots[pos].value != 0) {
            mSlots[pos].value = value;
            return;
        }
        if((mUsed + 1) * 2 <= ((size_t)1 << mSlotBits)) {
            mSlots[pos].hash = hash;
            mSlots[pos].value = value;
            mUsed++;
            return;
        }
        grow();
        set(hash, value);
        return;
    }
    mDense[hash] = value;
}

void HashIndex::grow() {
    Slot* old = mSlots;
    size_t oldCount = (size_t)1 << mSlotBits;
    mSlotBits++;

    if(mSlotBits >= HASH_INDEX_DENSE_BITS) {
        mSlots = NULL;
        mDense = (uint32*)allocZeroed((size_t)1 << HASH_BITS, sizeof(uint32));
        for(size_t i=0; i<oldCount; i++) {
            if(old[i].value != 0)
                mDense[old[i].hash] = old[i].value;
        }
    } else {
        mSlots = (Slot*)allocZeroed((size_t)1 << mSlotBits, sizeof(Slot));
        for(size_t i=0; i<oldCount; i++) {
            if(old[i].value != 0)
                mSlots[find(old[i].hash)] = old[i];
        }
    }
    free(old);
}

size_t HashIndex::memoryBytes() const {
    if(mDense)
        return sizeof(uint32) << HASH_BITS;
    return sizeof(Slot) << mSlotBits;
}
