#ifndef KMER_H
#define KMER_H

// includes
#include "common.h"
#include <vector>
#include <unordered_map>
#include <map>
#include "fastareader.h"
#include "options.h"
#include <fstream>

using namespace std;

// Iterates over all the k-mers of a sequence, skipping those with a base other than A/C/G/T
class KmerScanner
{
public:
    KmerScanner(const string& seq, int keylen) : mSeq(seq), mKeyLen(keylen), mEnd(0), mValidLen(0), mKey(0) {
        mMask = keylen >= 32 ? ~(uint64)0 : ((uint64)1 << (2*keylen)) - 1;
    }

    // get the next k-mer and its position, return false if there is no more
    inline bool next(uint64& key, uint32& pos) {
        while(mEnd < mSeq.length()) {
            uint64 val;
            switch(mSeq[mEnd++]) {
                case 'A': val = 0; break;
                case 'T': val = 1; break;
                case 'C': val = 2; break;
                case 'G': val = 3; break;
                default:
                    mValidLen = 0;
                    continue;
            }
            mKey = ((mKey << 2) | val) & mMask;
            if(++mValidLen >= mKeyLen) {
                key = mKey;
                pos = mEnd - mKeyLen;
                return true;
            }
        }
        return false;
    }

private:
    const string& mSeq;
    uint32 mKeyLen;
    uint32 mEnd;
    uint32 mValidLen;
    uint64 mKey;
    uint64 mMask;
};

class Kmer
{
public:
    Kmer(string filename, Options* opt);
    ~Kmer();
    void init(string filename);
    bool add(uint64 kmer64);
    void report();
    double getMeanHit();
    string getPlotX();
    string getPlotY();
    int getKmerCount();
    void reportJSON(ofstream& ofs);

    static uint64 seq2uint64(string& seq, uint32 pos, uint32 len, bool& valid);

private:
    void makeResults();

private:
    unordered_map<uint64, uint32> mKmerHits;
    FastaReader* mFastaReader;
    unordered_map<uint64, string> mNames;
    unordered_map<uint64, string> mSequences;
    map<string, uint32> mResults;
    Options* mOptions;
    bool resultMade;
};


#endif