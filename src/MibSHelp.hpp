/*===========================================================================*/
/* This file is part of a Mixed Integer Bilevel Solver                       */
/* developed using the BiCePS Linear Integer Solver (BLIS).                  */
/*                                                                           */
/* Authors: Scott DeNegre, Lehigh University                                 */
/*          Ted Ralphs, Lehigh University                                    */
/*          Sahar Tahernajad, Lehigh University                              */
/*                                                                           */
/* Copyright (C) 2007-2023 Lehigh University, Scott DeNegre, and Ted Ralphs. */
/* All Rights Reserved.                                                      */
/*                                                                           */
/* This software is licensed under the Eclipse Public License. Please see    */
/* accompanying file for terms.                                              */
/*===========================================================================*/

#ifndef MibSHelp_h_
#define MibSHelp_h_

#include <chrono>
using namespace std;
using namespace chrono;

//#############################################################################

struct LINKING_SOLUTION{
    int tag;
    double lowerObjValue;
    double UBObjValue;
    std::vector<double> lowerSolution;
    std::vector<double> UBSolution;
};

// feb223
struct IMPROVING_DIRECTION {
    std::vector<int> idx;
    std::vector<double> vals;
    std::vector<int> uselessIneqsIdx;
    std::vector<double> uselessIneqsVals;
    double quality = 0.0;
    double numIneqs = 0.0;
    double objVal = 0.0;
    /** How often the direction gave a cut, with recent uses counting more **/
    double score = 0.0;
    
    // Sparser directions first, then those with fewer and then less
    // useful inequalities. This must be a strict weak ordering for
    // std::sort (in particular, a < a must be false), so directions that
    // tie on all of these are ordered by their entries.
    bool operator<(const IMPROVING_DIRECTION& other) const {
        if (idx.size() != other.idx.size())
            return idx.size() < other.idx.size();
        if (numIneqs != other.numIneqs)
            return numIneqs < other.numIneqs;
        if (quality != other.quality)
            return quality < other.quality;
        if (idx != other.idx)
            return idx < other.idx;
        return vals < other.vals;
    }

    bool operator==(const IMPROVING_DIRECTION& other) const {
        return (idx == other.idx) && (vals == other.vals);
    }
};

struct ID_STATISTICS {
    int fracCalls;
    int intCalls;
    int fracCallSuccess;
    int intCallSuccess;
    int localSearchSuccess;
    int MILPSuccess;
    int poolSuccess;
    int localSearchCalls;
    int MILPCalls;
    int poolCalls;
    int intersectionSuccess;
    double cpuLocalSearch;
    double cpuMILP;
    double cpuPool;
};


#endif
