#include "virusdetector.h"

VirusDetector::VirusDetector(Options* opt){
    mOptions = opt;

    mKmer = NULL;
    if(!mOptions->kmerFile.empty())
        mKmer = new Kmer(mOptions->kmerFile, opt);

    mKmerCollection = NULL;
    if(!mOptions->kmerCollectionFile.empty())
        mKmerCollection = new KmerCollection(mOptions->kmerCollectionFile, opt);

    // no KMER file, the kmerKeyLen is not intialized
    if(mOptions->kmerKeyLen == 0)
        mOptions->kmerKeyLen = 25;
    mGenomes = NULL;
    if(!mOptions->genomeFile.empty())
        mGenomes = new Genomes(mOptions->genomeFile, opt);
    mHits = 0;
}

VirusDetector::~VirusDetector(){
    if(mKmer) {
        delete mKmer;
        mKmer = NULL;
    }
    if(mKmerCollection) {
        delete mKmerCollection;
        mKmerCollection = NULL;
    }
    if(mGenomes) {
        delete mGenomes;
        mGenomes = NULL;
    }
}

void VirusDetector::report() {
    if(mKmer) {
        cerr << "Coverage for target unique KMER file:"<<endl;
        mKmer->report();
    }
    if(mKmerCollection) {
        cerr << endl << "Detection result for provided KMER collection:"<<endl;
        mKmerCollection->report();
    }
    if(mGenomes) {
        //mGenomes->report();
    }
}

size_t VirusDetector::memoryBytes() {
    size_t bytes = 0;
    if(mKmerCollection)
        bytes += mKmerCollection->memoryBytes();
    if(mGenomes)
        bytes += mGenomes->memoryBytes();
    return bytes;
}

bool VirusDetector::detect(Read* r) {
    if(r->length() >= mOptions->longReadThreshold) {
        // long reads, split it
        vector<Read*> reads = r->split(mOptions->segmentLength);
        bool detected = false;
        for(int i=0; i<reads.size(); i++) {
            // recursive
            detected |= detect(reads[i]);
            delete reads[i];
            reads[i] = NULL;
        }
        return detected;
    }
    string& seq = r->mSeq.mStr;
    Sequence rSequence = ~(r->mSeq);
    string& rseq = rSequence.mStr;

    return scan(seq) | scan(rseq);
}

bool VirusDetector::scan(string& seq) {
    int hitCount = 0;

    int keylen = mOptions->kmerKeyLen;
    bool onlyHitOneGenome = true;
    uint32 lastGenomeID = 0;

    bool needAlignment = false;

    KmerScanner scanner(seq, keylen);
    uint64 key;
    uint32 pos;
    while(scanner.next(key, pos)) {
        // add to genome stats
        if(!needAlignment && mGenomes && mGenomes->hasKey(key)) {
            needAlignment = true;
            // nothing else to count
            if(!mKmer && !mKmerCollection)
                break;
        }

        // add to Kmer stas
        if(mKmer) {
            bool hit = mKmer->add(key);
            if(hit)
                hitCount++;
        }

        if(mKmerCollection) {
            uint32 gid = mKmerCollection->add(key);
            if(gid > 0) {
                if(lastGenomeID!=0 && gid!=lastGenomeID)
                    onlyHitOneGenome = false;
                lastGenomeID = gid;
            }
        }
    }

    if(mKmerCollection && onlyHitOneGenome && lastGenomeID>0)
        mKmerCollection->addGenomeRead(lastGenomeID);

    bool wellMapped = false;
    if(needAlignment && mGenomes)
        wellMapped = mGenomes->align(seq);

    return hitCount>0 || lastGenomeID>0 || wellMapped;
}