#pragma once

// The AnchorFilter1 flags as bad higher coverage anchors
// that can be discarded without introducing large anchor gaps
// in the reads.

// Shasta2.
#include "invalid.hpp"
#include "Journeys.hpp"
#include "ReadId.hpp"

// Boost libraries.
#include <boost/multi_index_container.hpp>
#include <boost/multi_index/member.hpp>
#include <boost/multi_index/ordered_index.hpp>
#include <boost/multi_index/hashed_index.hpp>

// Standard library.
#include "cstdint.hpp"
#include "vector.hpp"



namespace shasta2 {
    class AnchorFilter1;

    class Anchors;
    class ReadSummary;

    namespace MemoryMapped {
        template<class T> class Vector;
    }
}



class shasta2::AnchorFilter1 {
public:

    // This takes as input the Journeys constructed using all the Anchors.
    AnchorFilter1(
        uint32_t kHalf,
        uint64_t midAnchorCoverage,
        uint32_t anchorGapLengthThreshold,
        const MemoryMapped::Vector<ReadSummary>&,
        Anchors&,
        const Journeys&
    );

private:

    // EXPOSE WHEN CODE STABILIZES.
    const uint32_t kHalf;
    const uint64_t midAnchorCoverage;
    const uint32_t anchorGapLengthThreshold;

    // References to constructor arguments.
    const MemoryMapped::Vector<ReadSummary>& readSummaries;
    Anchors& anchors;
    const Journeys& journeys;

    // Control debug output.
    const bool debug = false;

    // Initially, flag as good the anchors with coverage 
    // up to midAnchorCoverage and as bad all remaining anchors.
    void initialAnchorFlag();

    // The position of an anchor in a read, as obtained from the AnchorMarkerInfo.
    class AnchorPosition {
        public:

         uint32_t positionInJourney = invalid<uint32_t>;
         uint32_t position = invalid<uint32_t>;

        AnchorPosition(
            uint32_t positionInJourney,
            uint32_t position) : 
            positionInJourney(positionInJourney),
            position(position)
            {}

        AnchorPosition() {}

        bool operator<(const AnchorPosition& that) const
        {
            return positionInJourney < that.positionInJourney;
        }
    };



    // The positions in the reads of the Anchors initially flagged as good.
    // Indexed by ReadId and sorted by position.
    // This is only used to create the initial AnchorGaps.
    vector< vector<AnchorPosition> > goodInitialAnchorPositions;
    void createGoodInitialAnchorPositions();
    void clearGoodInitialAnchorPositions();



    // A gap between successive good anchors in a read.
    // It can also describe the gap between the beginning of the read
    // and the first good anchor (initial AnchorGap), or the gap between the last
    // good anchor and the end of the read (final AnchorGap).

    class AnchorGap {
    public:

        ReadId readId = invalid<ReadId>;

        // The positions in this read of the two Anchors that define this gap.
        // For an initial AnchorGap, position0 is {invalid, k/2-1} 
        // (it precedes all Anchors).
        // For a final AnchorGap, position1 is {invalid, readLength - (k/2-1)}.
        // (it follows all Anchors).
        AnchorPosition position0;
        AnchorPosition position1;

        uint32_t length = invalid<uint32_t>;
        void setLength()
        {
            SHASTA2_ASSERT(position1.position > position0.position);
            length = position1.position - position0.position;
        } 

        // Constructor for an AnchorGap between two anchors.
        AnchorGap(
            ReadId readId,
            const AnchorPosition& position0,
            const AnchorPosition& position1) :
            readId(readId),
            position0(position0),
            position1(position1)
        {
            setLength();
        }

        // Constructor for an initial AnchorGap.
        class Initial {};
        AnchorGap(
            Initial, 
            ReadId readId,
            const AnchorPosition& position1,
            uint32_t kHalf) :
            readId(readId),
            position0(invalid<uint32_t>, kHalf - 1),
            position1(position1)
        {
            setLength();
        }

        // Constructor for a final AnchorGap.
        class Final {};
        AnchorGap(
            Final, 
            ReadId readId,
            const AnchorPosition& position0,
            uint32_t readLength,
            uint32_t kHalf) :
            readId(readId),
            position0(position0),
            position1(invalid<uint32_t>, readLength - (kHalf - 1))
        {
            setLength();
        }

        // Constructor for a trivial AnchorGap which covers the entire
        // length of the read. This is both an initial AnchorGap
        // and a finalAnchorGap.
        class Trivial {};
        AnchorGap(
            Trivial, 
            ReadId readId,
            uint32_t readLength,
            uint32_t kHalf) :
            readId(readId),
            position0(invalid<uint32_t>, kHalf - 1),
            position1(invalid<uint32_t>, readLength - (kHalf - 1))
        {
            setLength();
        }

        // Default constructor.
        // Creates an invalid AnchorGap.
        AnchorGap() {}

        bool isInitialGap() const
        {
            return position0.positionInJourney == invalid<uint32_t>;
        }

        bool isFinalGap() const
        {
            return position1.positionInJourney == invalid<uint32_t>;
        }

        bool isGapBetweenAnchors() const
        {
            return not (isInitialGap() or isFinalGap());
        }

        // This returns true if the AnchorGap contains Anchors that
        // could be used to split it.
        bool canSplit(const Journey&) const;

        // This returns the range of journey positions that could
        // be used to fill this AnchorGap.
        // It is a CLOSED range.
        // It will assert if this AnchorGap cannot be split.
        pair<uint32_t, uint32_t> splitRange(const Journey&) const;

        void write(ostream&) const;

        // Find out if this AnchorGap can be split at a given positionInJourney.
        // If it can, the AnchorGaps resulting from the split
        // are stored in the two areguments and the function returns true.
        // Otherwise it returns false.
        bool split(
            const AnchorPosition&, 
            AnchorGap&, 
            AnchorGap&) const;
    };



    // The AnchorGaps are stored in a multi-index_container
    // that supports the operations we need.

    // Index by ReadId.
    using IndexByReadId = boost::multi_index::hashed_non_unique
    <
        boost::multi_index::member 
        <
            AnchorGap,
            ReadId,
            &AnchorGap::readId
        >      
    >;

    // Index by decreasing length.
    using IndexByLength = boost::multi_index::ordered_non_unique
    <
        boost::multi_index::member 
        <
            AnchorGap,
            uint32_t,
            &AnchorGap::length
        >,
        std::greater<uint32_t>        
    >;

    using AnchorGaps = boost::multi_index_container
    <
        AnchorGap,
        boost::multi_index::indexed_by<IndexByReadId, IndexByLength> 
    >;

    AnchorGaps anchorGaps;
    auto& anchorGapsByReadId() 
    {
        return anchorGaps.get<0>();
    }
    auto& anchorGapsByLength() 
    {
        return anchorGaps.get<1>();
    }
  
    // Initialize the anchorGaps with the gaps present in
    // the initial good anchors.
    void initializeAnchorGaps();

    // Main iteration loop.
    // At each iteration, we attempt to split the longest AnchorGap
    // still present.
    void iterationLoop();
    void iteration();
    vector<AnchorGap> unresolvedGaps;

    // Split at this AnchorId all the AnchorGaps that contain it
    // and update the anchorGaps container.
    void split(AnchorId);

    void histogramAnchorsByCoverage() const;
    void writeUnresolvedGaps() const;
};
