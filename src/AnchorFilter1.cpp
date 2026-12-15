// Shasta2.
#include "AnchorFilter1.hpp"
#include "Anchor.hpp"
#include "Journeys.hpp"
#include "Reads.hpp"
#include "ReadSummary.hpp"
using namespace shasta2;

// Standard library.
#include <cmath>
#include "fstream.hpp"
#include <set>


AnchorFilter1::AnchorFilter1(
    uint32_t kHalf,
    uint64_t midAnchorCoverage,
    uint32_t anchorGapLengthThreshold,
    const MemoryMapped::Vector<ReadSummary>& readSummaries,
    Anchors& anchors,
    [[maybe_unused]] const Journeys& journeys) :
    kHalf(kHalf),
    midAnchorCoverage(midAnchorCoverage),
    anchorGapLengthThreshold(anchorGapLengthThreshold),
    readSummaries(readSummaries),
    anchors(anchors),
    journeys(journeys)
{
    // This takes as input the Journeys constructed using all the Anchors,
    // even the ones marked as bad. Check that this it the case.
    SHASTA2_ASSERT(journeys.totalSize() == anchors.anchorMarkerInfos.totalSize());

    // If midAnchorCoverage is 0, don't do anything.
    if(midAnchorCoverage == 0) {
        return;
    }

    // Initially, flag as good the anchors with coverage 
    // up to midAnchorCoverage and as bad all remaining anchors.
    initialAnchorFlag();

    // Find the positions in the reads of the Anchors now flagged as good.
    createGoodInitialAnchorPositions();

    // Initialize the anchorGaps with the gaps present in
    // the initial good anchors.
    initializeAnchorGaps();

    // We no longer need the goodInitialAnchorPositions.
    clearGoodInitialAnchorPositions();

    // Main iteration loop.
    // At each iteration, we attempt to split the longest AnchorGap
    // still present.
    iterationLoop();

    histogramAnchorsByCoverage();
    writeUnresolvedGaps();
}



// Initially, flag as good the anchors with coverage 
// up to midAnchorCoverage and as bad all remaining anchors.
void AnchorFilter1::initialAnchorFlag()
{
    uint64_t goodAnchorCount = 0;
    for(AnchorId anchorId=0; anchorId<anchors.size(); anchorId++) {
        const uint64_t coverage = anchors[anchorId].coverage();
        anchors.anchorData[anchorId].isBad = (coverage > midAnchorCoverage);
        if(not anchors.anchorData[anchorId].isBad) {
            ++goodAnchorCount;
        }
    }
    cout << "Out of " << anchors.size() << " anchors, " <<
        goodAnchorCount << 
        " with coverage up to " << midAnchorCoverage << 
        " where initially flagged as good." << endl;
}



void AnchorFilter1::createGoodInitialAnchorPositions()
{
    const Reads& reads = anchors.reads;
    const uint64_t readCount = reads.readCount();

    goodInitialAnchorPositions.resize(readCount);

    // Loop over the Anchors currently marked as good.
    for(AnchorId anchorId=0; anchorId<anchors.size(); anchorId++) {
        if(anchors.anchorData[anchorId].isBad) {
            continue;
        }
        const Anchor anchor = anchors[anchorId];

        // Loop over strand 0 AnchorMarkerInfos of this Anchor.
        for(const AnchorMarkerInfo& markerInfo: anchor) {
            const OrientedReadId orientedReadId = markerInfo.orientedReadId;
            if(orientedReadId.getStrand() != 0) {
                continue;
            }
            const ReadId readId = orientedReadId.getReadId();

            // The assertion can fail if the Journeys were not created using all the Anchors.
            SHASTA2_ASSERT(markerInfo.positionInJourney != invalid<uint32_t>); 

            // Store this position.
            goodInitialAnchorPositions[readId].push_back(AnchorPosition(markerInfo.positionInJourney, markerInfo.position));
        }
    }

    // Sort by position, for each read.
    for(auto& v: goodInitialAnchorPositions) {
        sort(v.begin(), v.end());
    }

}



void AnchorFilter1::clearGoodInitialAnchorPositions()
{
    goodInitialAnchorPositions.clear();
    goodInitialAnchorPositions.shrink_to_fit();
}



// Initialize the anchorGaps with the gaps present in
// the initial good anchors.
void AnchorFilter1::initializeAnchorGaps()
{

    const Reads& reads = anchors.reads;
    const uint64_t readCount = reads.readCount();

    for(ReadId readId=0; readId<readCount; readId++) {

        // Exclude reads marked as palindromic or with high error rate.
        const ReadSummary& readSummary = readSummaries[readId];
        if(readSummary.isPalindromic) {
            continue;
        }
        if(readSummary.hasHighErrorRate) {
            continue;
        }

        // Get the positions of the good anchors in this read.
        const vector<AnchorPosition>& anchorPositions = goodInitialAnchorPositions[readId];



        // Find the large AnchorGaps in this read.
        const uint32_t readLength = uint32_t(anchors.reads.getReadSequenceLength(readId));
        SHASTA2_ASSERT(readLength > 0);
        if(anchorPositions.empty()) {

            // There are no good anchors on this read.
            // The entire length of the read is an AnchorGap.
            // This should not happen too much because we skip reads marked
            // palindromic or with high error rates.
            const AnchorGap anchorGap(AnchorGap::Trivial(), readId, readLength, kHalf);
            if(anchorGap.length >= anchorGapLengthThreshold) {
                anchorGaps.insert(anchorGap);
            }

        } else {

            // Initial AnchorGap.
            const AnchorGap initialAnchorGap(AnchorGap::Initial(), readId,
                anchorPositions.front(), kHalf);
            if(initialAnchorGap.length >= anchorGapLengthThreshold) {
                anchorGaps.insert(initialAnchorGap);
            }

            for(uint64_t i1=1; i1<anchorPositions.size(); i1++) {
                const uint64_t i0 = i1 - 1;
                const AnchorGap anchorGap(readId,
                    anchorPositions[i0], anchorPositions[i1]);
                if(anchorGap.length >= anchorGapLengthThreshold) {
                    anchorGaps.insert(anchorGap);
                }
            }

            // Final AnchorGap.
            const AnchorGap finalAnchorGap(
                AnchorGap::Final(),
                readId,
                anchorPositions.back(), readLength, kHalf);
            if(finalAnchorGap.length >= anchorGapLengthThreshold) {
                anchorGaps.insert(finalAnchorGap);
            }
        }
    }

    cout << "Found " << anchorGaps.size() << " initial anchor gaps for " <<
        readCount << " reads." << endl;

}



// Main iteration loop.
void AnchorFilter1::iterationLoop()
{
    while(not anchorGaps.empty()) {
        iteration();
    }

    cout << "Unable to resolve " << unresolvedGaps.size() <<
        " anchor gaps." << endl;
}



// At each iteration, we attempt to split the longest AnchorGap
// still present.
void AnchorFilter1::iteration()
{

    // Get the longest AnchorGap still present.
    SHASTA2_ASSERT(not anchorGaps.empty());
    const auto it = anchorGapsByLength().begin();
    const AnchorGap& anchorGap = *it;

    const ReadId readId = anchorGap.readId;
    const Journey& journey = journeys[OrientedReadId(readId, 0)];

    // If there are no Anchors that can be used to split this AnchorGap,
    // just remove it from the anchorGaps and add it to the unresolvedGaps;
    if(not anchorGap.canSplit(journey)) {
        unresolvedGaps.push_back(anchorGap);
        anchorGapsByLength().erase(it);
        return;
    }

    // Ok, if getting here there is at least one Anchor 
    // that can be used to split this AnchorGap.
    // Find the first and last usable positions in journey.
    auto[firstPositionInJourney, lastPositionInJourney] = anchorGap.splitRange(journey); 

    if(debug) {
        cout << "Attempting to split the currently longest AnchorGap: ";
        anchorGap.write(cout);
        cout << endl;
    }



    // Find the optimal split of this AnchorGap.
    uint32_t bestPositionInJourney = invalid<uint32_t>;
    double bestScore = std::numeric_limits<double>::max();
    for(uint32_t positionInJourney=firstPositionInJourney; positionInJourney<=lastPositionInJourney; positionInJourney++) {
        const AnchorId anchorId = journey[positionInJourney];
        const Anchor anchor = anchors[anchorId];
        const uint64_t coverage = anchor.coverage();
        const uint32_t position = anchors.getPosition(anchorId, OrientedReadId(readId, 0));

        if(false) {
            cout << "Evaluating split at " << positionInJourney << "/" << position << ": " << 
                anchorIdToString(anchorId) << " coverage " << coverage << endl;
        }

        uint32_t leftLength = position - anchorGap.position0.position;
        uint32_t rightLength = anchorGap.position1.position - position;
        SHASTA2_ASSERT(leftLength > 0);
        SHASTA2_ASSERT(rightLength > 0);

        // Compute a score if we split here.
        // A low score is better. Start with a bad score.
        double score = std::numeric_limits<double>::max();  
        const double leftSlope  = double(coverage - midAnchorCoverage) / double(leftLength);
        const double rightSlope = double(coverage - midAnchorCoverage) / double(rightLength);
        score = max(leftSlope, rightSlope);
        if(score < bestScore) {
            bestPositionInJourney = positionInJourney;
            bestScore = score;    
        }
    }
    SHASTA2_ASSERT(bestPositionInJourney != invalid<uint32_t>);
    const AnchorId anchorId = journey[bestPositionInJourney];
    const Anchor anchor = anchors[anchorId];
    if(debug) {
        cout << "Splitting at " << bestPositionInJourney << " " <<
            anchorIdToString(anchorId) << ", coverage " <<
            anchor.coverage() << endl; 
    }

    // Ok, we will flag this Anchor and its reverse complement as good.
    // But we have to split all the AnchorGaps that contain them.
    const AnchorId anchorIdRc = reverseComplementAnchorId(anchorId);
    anchors.anchorData[anchorId].isBad = false;
    anchors.anchorData[anchorIdRc].isBad = false;
    split(anchorId);
    split(anchorIdRc);

}



bool AnchorFilter1::AnchorGap::canSplit(const Journey& journey) const
{
    // If the journey is empty, there are no Anchors 
    // that can be used to fill this AnchorGap.
    if(journey.empty()) {
        return false;
    }

    // If this is an initial AnchorGap and the positionInJourney1 is 0,
    // there are no Anchors 
    // that can be used to fill this AnchorGap.
    if(isInitialGap() and (position1.positionInJourney == 0)) {
        return false;
    } 

    // If this is a final AnchorGap and the positionInJourney0 is journey.size()-1,
    // there are no Anchors 
    // that can be used to fill this AnchorGap.
    if(isFinalGap() and (position0.positionInJourney == journey.size() - 1)) {
        return false;
    } 

    // If this is a gap between two Anchors and the positions in journeys 
    // ae consecutive, there are no Anchors 
    // that can be used to fill this AnchorGap.
    if(isGapBetweenAnchors() and (position1.positionInJourney == position0.positionInJourney + 1)) {
        return false;
    } 

    // In all other cases, there is at least an Anchor
    // internal to this AnchorGap that can be used to split it.
    return true;
}



// This returns the range of hourney positions that could
// be used to fill this AnchorGap.
// It is a CLOSED range.
// It will assert if this AnchorGap cannot be split.
pair<uint32_t, uint32_t> AnchorFilter1::AnchorGap::splitRange(
    const Journey& journey) const
{
    uint32_t firstPositionInJourney;
    if(isInitialGap()) {
        firstPositionInJourney = 0;
    } else {
        firstPositionInJourney = position0.positionInJourney + 1;
    }
    uint32_t lastPositionInJourney;
    if(isFinalGap()) {
        lastPositionInJourney = uint32_t(journey.size()) - 1;
    } else {
        lastPositionInJourney = position1.positionInJourney - 1;
    }
    SHASTA2_ASSERT(firstPositionInJourney < journey.size());
    SHASTA2_ASSERT(lastPositionInJourney < journey.size());
    SHASTA2_ASSERT(firstPositionInJourney <= lastPositionInJourney);

    return {firstPositionInJourney, lastPositionInJourney};

}



void AnchorFilter1::AnchorGap::write(ostream& s) const
{
    // ReadId.
    s << readId << ":";

    // Positions in journey.
    s << "[";
    if(position0.positionInJourney == invalid<uint32_t>) {
        s << "*";
    } else {
        s << position0.positionInJourney;
    }
    s << ",";
    if(position1.positionInJourney == invalid<uint32_t>) {
        s << "*";
    } else {
        s << position1.positionInJourney;
    }
    s << "]";

    // Base positions and length.
    s << "[" << position0.position << "," << position1.position << "]";
    s << length;
}



// Split at this AnchorId all the AnchorGaps that contain it
// and update the anchorGaps container.
void AnchorFilter1::split(AnchorId anchorId)
{
    
    const Anchor anchor = anchors[anchorId];
    for(const AnchorMarkerInfo& markerInfo: anchor) {
        const OrientedReadId orientedReadId = markerInfo.orientedReadId;    
        if(orientedReadId.getStrand() != 0) {
            continue;
        }
        const ReadId readId = orientedReadId.getReadId();

        // See if we have an AnchorGap for this read that contains
        // this positionInJourney.
        // There can be no more than one.
        // If we find it, we split it.
        auto[itBegin, itEnd] = anchorGapsByReadId().equal_range(readId);
        for(auto it=itBegin; it!=itEnd; ++it) {
            const AnchorGap& anchorGap = *it;

            AnchorGap leftAnchorGap;
            AnchorGap rightAnchorGap;
            if(anchorGap.split(
                AnchorPosition(markerInfo.positionInJourney, markerInfo.position), 
                leftAnchorGap, rightAnchorGap)) {

                // Ok, the split is successful so we can replace this AnchorGap
                // with the result of the split.
                anchorGaps.erase(it);
                if(leftAnchorGap.length >= anchorGapLengthThreshold) {
                    anchorGaps.insert(leftAnchorGap);
                    if(debug) {
                        cout << "Stored new left AnchorGap ";
                        leftAnchorGap.write(cout);
                        cout << endl;
                    }
                }
                if(rightAnchorGap.length >= anchorGapLengthThreshold) {
                    anchorGaps.insert(rightAnchorGap);
                    if(debug) {
                        cout << "Stored new right AnchorGap ";
                        rightAnchorGap.write(cout);
                        cout << endl;
                    }
                }

                break;
            }
        }
    }
}



// Find out if this AnchorGap can be split at a given positionInJourney.
// If it can, the AnchorGaps resulting from the split
// are stored in the two arguments and the function returns true.
// Otherwise it returns false.
bool AnchorFilter1::AnchorGap::split(
    const AnchorPosition& splitAnchorPosition,
    AnchorGap& leftAnchorGap, 
    AnchorGap& rightAnchorGap) const
{
    const uint32_t splitPosition = splitAnchorPosition.position;

    if(splitPosition <= position0.position) {
        return false;
    }
    if(splitPosition >= position1.position) {
        return false;
    }


    // Ok, we can split.
    leftAnchorGap = *this;
    leftAnchorGap.position1 = splitAnchorPosition;
    leftAnchorGap.setLength();
    rightAnchorGap = *this;
    rightAnchorGap.position0 = splitAnchorPosition;
    rightAnchorGap.setLength();

    return true;
}



void AnchorFilter1::histogramAnchorsByCoverage() const
{
    // histogram[coverage] stored (good, bad) number of anchors at coverage.
    vector< pair<uint64_t, uint64_t> > histogram;

    uint64_t inUseCount = 0;
    for(AnchorId anchorId=0; anchorId<anchors.size(); anchorId++) {
        const uint64_t coverage = anchors[anchorId].coverage();
        if(histogram.size() <= coverage) {
            histogram.resize(coverage + 1, {0, 0});
        }
        const AnchorData& anchorData = anchors.anchorData[anchorId];
        if(anchorData.isBad) {
            ++histogram[coverage].second;
        } else {
            ++histogram[coverage].first;
            ++inUseCount;
        }
    }

    ofstream csv("AnchorsCoverageHistogram.csv");
    csv << "Coverage,Good,Bad,Total\n";
    for(uint64_t coverage=0; coverage<histogram.size(); coverage++) {
        const uint64_t goodCount = histogram[coverage].first;
        const uint64_t badCount = histogram[coverage].second;
        const uint64_t totalCount = goodCount + badCount;
        if(totalCount > 0) {
            csv << coverage << ",";
            csv << goodCount << ",";
            csv << badCount << ",";
            csv << totalCount << "\n";
        }
    }

    cout << "After anchor filtering 1, " << inUseCount <<
        " anchors remain in use out of " << anchors.size() << " total." << endl;
}



void AnchorFilter1::writeUnresolvedGaps() const
{
    ofstream csv("UnresolvedAnchorGaps.csv");
    csv << "ReadId,PositionInJourney0,PositionInJourney1,Position0,Position1,"
        "Length,\n";

    for(const AnchorGap& gap: unresolvedGaps) {
        csv << gap.readId << ",";

        if(gap.isInitialGap()) {
            csv << "Initial gap,";
        } else {
            csv << gap.position0.positionInJourney << ",";
        }

        if(gap.isFinalGap()) {
            csv << "Final gap,";
        } else {
            csv << gap.position1.positionInJourney << ",";
        }

        csv << gap.position0.position << ",";
        csv << gap.position1.position << ",";
        csv << gap.length << ",";
        csv << "\n";
    }
}
