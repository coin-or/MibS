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

#include "OsiCbcSolverInterface.hpp"

#include "MibSCutGenerator.hpp"
#include "MibSParams.hpp"
#include "MibSTreeNode.hpp"
#include "MibSSolution.hpp"
#include "MibSConstants.hpp"
#include "MibSConfig.hpp"
#include "MibSHelp.hpp"

#include "BlisConGenerator.h"
#include "BlisConstraint.h"
#include "BlisHelp.h"
#include "BlisVariable.h"

#ifdef COIN_HAS_SYMPHONY
#include "OsiSymSolverInterface.hpp"
#include "symphony.h"
#endif

#ifdef COIN_HAS_CPLEX
#include "cplex.h"
#include "OsiCpxSolverInterface.hpp"
#endif

#if  COIN_HAS_MPI
#include "AlpsKnowledgeBrokerMPI.h"
#else
#include "AlpsKnowledgeBrokerSerial.h"
#endif

#ifdef COIN_HAS_SYMPHONY
#include "OsiSymSolverInterface.hpp"
#endif

#include <chrono>
#include <cstdint>
using namespace std;
using namespace chrono;

// #define DEBUG_IMPROV_DIR

//#############################################################################
MibSCutGenerator::MibSCutGenerator(MibSModel *mibs)
{
  localModel_ = mibs;
  setName("MIBS");
  setModel(localModel_);
  auxCount_ = 0;
  upper_ = 0.0;
  maximalCutCount_ = 0;
  numCalledBoundCut_ = -1;
  isBigMBendBinSet_ = false;
  bigMBendBin_ = 0.0;
  ImprovingDirectionICSolver_ = 0;
  
  // feb223
  G2ColOrd_ = 0; 
  if (localModel_->MibSPar_->entry(MibSParams::maxFeasImprovingDirections) > 0)
    feasImprDirs_.reserve(localModel_->MibSPar_->entry(MibSParams::maxFeasImprovingDirections));

}

//#############################################################################
MibSCutGenerator::~MibSCutGenerator()
{
    if(ImprovingDirectionICSolver_) delete ImprovingDirectionICSolver_;
    
    // feb223
    if (G2ColOrd_) delete G2ColOrd_;

}

//#############################################################################
int
MibSCutGenerator::bilevelFeasCut1(BcpsConstraintPool &conPool)
{

    /** Add bilevel feasibility cut **/

    bool allowRemoveCut(localModel_->MibSPar_->entry
			(MibSParams::allowRemoveCut));

    bool useNewPureIntCut(localModel_->MibSPar_->entry
			  (MibSParams::useNewPureIntCut));

    MibSTreeNode * node = static_cast<MibSTreeNode *>(localModel_->activeNode_);

    int newPureIntCutDepthLb(localModel_->MibSPar_->entry
			     (MibSParams::newPureIntCutDepthLb));

    int newPureIntCutDepthUb(localModel_->MibSPar_->entry
			     (MibSParams::newPureIntCutDepthUb));

    OsiSolverInterface * solver = localModel_->solver();

    const int numCols = solver->getNumCols();
    const int numRows = solver->getNumRows();
    const CoinPackedMatrix * matrix = solver->getMatrixByCol();
    MibSBilevel *bS = localModel_->bS_;
    int i(0), j(0);
    int numCuts(0);
    double etol(localModel_->etol_);
    const char * rowsense = solver->getRowSense();

    if(!bS->isIntegral_) return 0;

    bS->isIntegral_ = false;

    /** Find binding constraints at current solution **/
    int * binding = getBindingCons();

    if(!binding){
	std::cout << "No binding constraints set." << std::endl;
	abort();
    }

    double upper(getCutUpperBound());
    //double upper(- getCutUpperBound());
    double cutlb(- solver->getInfinity());
    double cutub(upper - 1.0);

    //double EPS(0.01);
    //double cutub(upper - EPS);

    std::vector<int> indexList;
    std::vector<double> valsList;
    double * tempVals = new double[numCols];
    CoinFillN(tempVals, numCols, 0.0);
    double value(0.0);
    int mult(0);
    double *leftHandSide = new double[numCols];
    CoinFillN(leftHandSide, numCols, 0.0);

    for(i = 0; i < numCols; i++){
	for(j = 0; j < numRows; j++){
	    value = matrix->getCoefficient(j, i);
	    switch(rowsense[j]){
	    case 'L':
		mult = 1;
		break;
	    case 'G':
		mult = -1;
		break;
	    case 'E':
		std::cout
		    << "MibS cannot currently handle equality constraints." << std::endl;
		abort();
		break;
	    case 'R':
		std::cout
		    << "MibS cannot currently handle range constraints." << std::endl;
		abort();
		break;
	    }
	    tempVals[i] += binding[j] * value * mult;
	}

	tempVals[i] += binding[numRows + i]; // variable upper bound
	tempVals[i] += - binding[numRows + numCols + i]; // variable lower bound

	if((tempVals[i] > etol) || (tempVals[i] < - etol)){
	    leftHandSide[i] = -1 * tempVals[i];
	    indexList.push_back(i);
	    valsList.push_back(tempVals[i]);
	}
    }

    bool shouldUseNewPureIntCut(false);
    int depth(0);
    bool shouldPrune(false);

    if(useNewPureIntCut == true){
	depth = node->getDepth();
	if((newPureIntCutDepthLb >= 0) && (newPureIntCutDepthUb >= 0)){
	    if((depth >= newPureIntCutDepthLb) && (depth <= newPureIntCutDepthUb)){
		shouldUseNewPureIntCut = true;
	    }
	}
	else if(newPureIntCutDepthLb >= 0){
	    if(depth >= newPureIntCutDepthLb){
		shouldUseNewPureIntCut = true;
	    }
	}
	else if(newPureIntCutDepthUb >= 0){
	    if(depth <= newPureIntCutDepthUb){
		shouldUseNewPureIntCut = true;
	    }
	}
	else{
	    shouldUseNewPureIntCut = true;
	}
    }

    if(shouldUseNewPureIntCut == true){
	double tmpCutUb(0.0);
	boundCuts(conPool, leftHandSide, tmpCutUb, shouldPrune);

	if(shouldPrune == true){
	    //localModel_->counterGood_ ++;
	    localModel_->bS_->shouldPrune_ = true;
	}
	else{
	    tmpCutUb = floor(tmpCutUb + etol);

	    if(tmpCutUb < cutub){
		//localModel_->counterGood_ ++;
		cutub = tmpCutUb;
	    }
	    else{
		//localModel_->counterBad_ ++;
	    }
	}
    }

    assert(indexList.size() == valsList.size());

    if(shouldPrune == false){
	numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, allowRemoveCut);
    }

    delete [] binding;
    delete [] tempVals;

    return numCuts;

}

//#############################################################################
int
MibSCutGenerator::bilevelFeasCut2(BcpsConstraintPool &conPool)
{

  OsiSolverInterface * solver = localModel_->solver();

  const int numCols = solver->getNumCols();
  int i(0);
  int numCuts(0);
  double etol(localModel_->etol_);



  double cutlb(- solver->getInfinity());
  double cutub(solver->getInfinity());

  std::vector<int> indexList;
  std::vector<double> valsList;

  /* 
     returns a double with the values [alpha | beta | gamma]
     indexed 0..n1-1, n1..n1+n2-1, n1+n2
  */

  double * cutVals = findDeepestLandPCut_ValFunc();  
  //double * cutVals = findDeepestLandPCut1();  
  double val(0.0);

  /* find the nonzero entries and convert to <= constraint */

  if(0)
     std::cout << "cut coeffs" << std::endl;

  for(i = 0; i < numCols; i++){
    val = cutVals[i];
    if(0)
      std::cout << i << ": " << -val << std::endl;
    if((val > etol) || (val < - etol)){
      // entry is nonzero
      indexList.push_back(i);
      valsList.push_back(- val);
    }
  }

  if(0)
    std::cout << "cutub: " << -cutVals[numCols] << std::endl;

  cutub = - cutVals[numCols]; //gamma

  assert(indexList.size() == valsList.size());

  numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, true);

  delete [] cutVals;
  return numCuts;

}

//#############################################################################
int
MibSCutGenerator::feasibilityCuts(BcpsConstraintPool &conPool)
{

  /** Add bilevel feasibility cuts, as appropriate **/

  //std::cout << "Generating MIBS Cuts." << std::endl;

  //bool simpleCutOnly 
  //= localModel_->MibSPar_->entry(MibSParams::simpleCutOnly);
    
   bool useIntegerNoGoodCut 
	= localModel_->MibSPar_->entry(MibSParams::useIntegerNoGoodCut);

   bool useValFuncCut 
    = localModel_->MibSPar_->entry(MibSParams::useValFuncCut);

  if(useIntegerNoGoodCut && !useValFuncCut){
    return bilevelFeasCut1(conPool);
  }
  else if(!useIntegerNoGoodCut && useValFuncCut){
    return bilevelFeasCut2(conPool);
  }
  else if(useIntegerNoGoodCut && useValFuncCut){
     return (bilevelFeasCut1(conPool) + bilevelFeasCut2(conPool));
  }
  else{
    //std::cout << "No MIBS Cuts generated" << std::endl;
    return 0;
  }

}

//#############################################################################
int
MibSCutGenerator::intersectionCuts(BcpsConstraintPool &conPool,
				   double *optLowerSolution,
                                   MibSIntersectionCutType ICType)
{
    
	MibSBilevelFreeSetTypeISIC bilevelFreeSetType =
	    static_cast<MibSBilevelFreeSetTypeISIC>
	    (localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC));

  MibSImprovingDirectionType improvingDirectionType =
	    static_cast<MibSImprovingDirectionType>
	    (localModel_->MibSPar_->entry(MibSParams::improvingDirectionType));

  MibSTreeNode * node = static_cast<MibSTreeNode *>(localModel_->activeNode_);
  int depth = node->getDepth();
  int localSearchLb = localModel_->MibSPar_->entry(MibSParams::useLocalSearchDepthLb);
  int localSearchUb = localModel_->MibSPar_->entry(MibSParams::useLocalSearchDepthUb);

	
	int useLinkingSolutionPool(localModel_->MibSPar_->entry
		       (MibSParams::useLinkingSolutionPool));

	bool allowRemoveCut(localModel_->MibSPar_->entry(MibSParams::allowRemoveCut));

	OsiSolverInterface * solver = localModel_->solver();

	const double * sol = solver->getColSolution();

	const CoinPackedMatrix * matrix = solver->getMatrixByRow();

	CoinWarmStartBasis * ws =
	    dynamic_cast<CoinWarmStartBasis*>(solver->getWarmStart());

	MibSBilevel *bS = localModel_->bS_;
	    
	int numStruct, numArtf;
	int i,j,index;
	int numCuts(0);
	bool intersectionFound(true);
	
	numStruct = ws->getNumStructural();
	
	numArtf = ws->getNumArtificial();
	
	double etol(localModel_->etol_);
	double value(0.0);
	int numBasicOrig(numArtf);
	int numNonBasicOrig(numStruct);
	int numBasic(0);
	int numNonBasic(0);
	int newBasic(0);
	int numCols(numStruct+numArtf);
	int numRows(numArtf);
	int lCols(localModel_->getLowerDim());
	int lRows(localModel_->getLowerRowNum());

	bool isTimeLimReached(false);

	const double * colLb = solver->getColLower();
	const double * colUb = solver->getColUpper();

	double *lpSol = new double[numStruct];
	memcpy(lpSol, sol, sizeof(double) * numStruct);

	for(i = 0; i < numStruct; i++){
	    value = lpSol[i];
	    if(fabs(floor(value + 0.5) - value) <= etol){
		lpSol[i] = floor(value + 0.5);
	    }
	}
		
	int * rstat = new int[numArtf]();
	int * cstat = new int[numStruct]();

	for(i = 0; i < numArtf; i++){
	    switch (ws->getArtifStatus(i)){
	    case CoinWarmStartBasis::basic:
		rstat[i] = VAR_BASIC;
		break;
	    case CoinWarmStartBasis::atLowerBound:
		rstat[i] = VAR_AT_LB;
		break;
	    case CoinWarmStartBasis::atUpperBound:
		rstat[i] = VAR_AT_UB;
		break;
	    case CoinWarmStartBasis::isFree:
		rstat[i] = VAR_FREE;
		break;
	    case CoinWarmStartBasis::superBasic:
                assert(false);
                break;
	    }
	}

	for(i = 0; i < numStruct; i++){
	    switch (ws->getStructStatus(i)){
	    case CoinWarmStartBasis::basic:
		cstat[i] = VAR_BASIC;
		break;
	    case CoinWarmStartBasis::atLowerBound:
		cstat[i] = VAR_AT_LB;
		if((colLb[i] > etol) || (fabs(colLb[i] - colUb[i]) < etol)){
		    newBasic ++;
		}
		break;
	    case CoinWarmStartBasis::atUpperBound:
		cstat[i] = VAR_AT_UB;
		newBasic ++;
		break;
	    case CoinWarmStartBasis::isFree:
		cstat[i] = VAR_FREE;
		break;
	    case CoinWarmStartBasis::superBasic:
                assert(false);
                break;
	    }
	}
	
	numNonBasic = numNonBasicOrig;
	numBasic = numBasicOrig + newBasic;
	
	solver->enableSimplexInterface(1);
	
	int * basicIndexTmp = new int[numBasicOrig];
	
	solver->getBasics(basicIndexTmp);
	
	int * basicIndex = new int[numBasic];
	
	for(i = 0 ; i < numBasicOrig; i++){
	    basicIndex[i] = basicIndexTmp[i];
	}

	int cnt(numBasicOrig);
	const char * rowsense = solver->getRowSense();
	
	for(i = 0; i < numStruct; i++){
	    if((cstat[i] == VAR_AT_LB) &&
	       ((colLb[i] > etol) || (fabs(colLb[i] - colUb[i]) < etol))){
		basicIndex[cnt] = i;
		cnt ++;
	    }
	    else if(cstat[i] == VAR_AT_UB){
		basicIndex[cnt] = i;
		cnt ++;
	    }
	}
	
	int * isBasic = new int[numCols]();
	
	for(i = 0; i < numBasic; i++){
	    index = basicIndex[i];
	    isBasic[index] = 1;
	}
	
	cnt = 0;

	//get Optimal tableau

	// The basic structural variables, and their positions in the basis
	int numSupport(0);
	int * supportPos = new int[numBasicOrig];
	int * support = new int[numBasicOrig];
	for(j = 0; j < numBasicOrig; j++){
	    if(basicIndex[j] < numStruct){
		supportPos[numSupport] = j;
		support[numSupport] = basicIndex[j];
		numSupport++;
	}
	}

	MibSRays extRay(numStruct, numNonBasic, numSupport, support);
	double * rayValues = NULL;
	int k(0);

	double * coef = new double[numRows];

	int mult(1);

	for(i = 0; i < numCols; i++){
	    if(isBasic[i] < 1){
		mult = 1;
		solver->getBInvACol(i,coef);
		if((i >= numStruct) && (i-numStruct < numArtf)){
		    if(rowsense[i-numStruct] == 'G'){
			mult = -1;
		    }
		}
		rayValues = extRay.getSupportValues(cnt);
		for(k = 0; k < numSupport; k++){
		    rayValues[k] = -1 * mult * coef[supportPos[k]];
		}
		if(i < numStruct){
		    extRay.setOwn(cnt, i, 1);
		}
		cnt++;
	    }
	}

	for(i = 0; i < numStruct; i++){
	    if(cstat[i] == VAR_AT_LB){
		if(fabs(colLb[i] - colUb[i]) < etol){
		    solver->getBInvACol(i,coef);
		    rayValues = extRay.getSupportValues(cnt);
		    if(colLb[i] > etol){
			for(k = 0; k < numSupport; k++){
			    rayValues[k] = -1 * coef[supportPos[k]];
			    }
			extRay.setOwn(cnt, i, 1);
			cnt++;
		    }
		    else{
			for(k = 0; k < numSupport; k++){
			    rayValues[k] = coef[supportPos[k]];
			    }
			extRay.setOwn(cnt, i, -1);
			cnt++;
		    }
		}
		else if(colLb[i] > etol){
		    solver->getBInvACol(i,coef);
		    rayValues = extRay.getSupportValues(cnt);
		    for(k = 0; k < numSupport; k++){
			rayValues[k] = -1 * coef[supportPos[k]];
			}
		    extRay.setOwn(cnt, i, 1);
		    cnt++;
		}
	    }
	    else if(cstat[i] == VAR_AT_UB){
		solver->getBInvACol(i,coef);
		rayValues = extRay.getSupportValues(cnt);
		for(k = 0; k < numSupport; k++){
		    rayValues[k] = coef[supportPos[k]];
		    }
		extRay.setOwn(cnt, i, -1);
		cnt++;
	    }
	}
	
	delete [] supportPos;
	delete [] support;
	
	std::vector<double> alpha(numNonBasic);

	bool shouldFindBestSol(true);
	if(((useLinkingSolutionPool != PARAM_ON) &&
	    ((bS->isUBSolved_ == true) || ((bS->isLowerSolved_ == true) &&
					   (bS->isProvenOptimal_ == false)))) ||
	   ((useLinkingSolutionPool == PARAM_ON) &&
	    ((bS->tagInSeenLinkingPool_ == MibSLinkingPoolTagLowerIsInfeasible) ||
	     (bS->tagInSeenLinkingPool_ == MibSLinkingPoolTagUBIsSolved)))){
	    shouldFindBestSol = false;
	}
	switch(ICType){
	case MibSIntersectionCutImprovingSolution:
	    {
		if(bilevelFreeSetType == MibSBilevelFreeSetTypeISICWithNewLLSol){
		    //it shows which lower level rows are not
		    //necessary to be included in the convex set
		    double *uselessIneqs = new double[lRows];
		    double *lowerLevelSol = new double[lCols];
		    CoinZeroN(uselessIneqs, lRows);
		    CoinZeroN(lowerLevelSol, lCols);
		    if (!findLowerLevelSolImprovingSolutionIC(uselessIneqs, lowerLevelSol, sol)){
                       delete [] uselessIneqs;
                       delete [] lowerLevelSol;
                       goto TERM_INTERSECTIONCUT;
                    }
		    intersectionFound = getAlphaIC(extRay, uselessIneqs, lowerLevelSol,
						   numStruct, numNonBasic, sol, alpha);

		    if(intersectionFound == false){
			localModel_->bS_->shouldPrune_ = true;
		    }
		    
		    delete [] uselessIneqs;
		    delete [] lowerLevelSol;
		}
		else{
                   intersectionFound = getAlphaIC(extRay, NULL, optLowerSolution,
                                                  numStruct, numNonBasic, sol,
                                                  alpha);
                   if(intersectionFound == false){
                      localModel_->bS_->shouldPrune_ = true;
                   }
		}
		break;
	    }
        case MibSIntersectionCutImprovingDirection:
	    {
		double *uselessIneqs = new double[lRows + 2 * lCols];
    double *lowerLevelSol = new double[lCols];
    CoinZeroN(uselessIneqs, lRows + 2 * lCols);
    CoinZeroN(lowerLevelSol, lCols);
		isTimeLimReached = false;
    bool foundSolution(false);
    double startTime, endTime;
    // The directions found at the previous point
    feasImprDirs_.clear();
    const bool usePool(localModel_->MibSPar_->entry
                       (MibSParams::useImprovingDirectionPool) == PARAM_ON);
    if (usePool) {
      foundSolution = findImprovingDirectionInPool(uselessIneqs, lowerLevelSol, lpSol);
    }
    if (!foundSolution &&
        improvingDirectionType == MibSImprovingDirectionTypeOptSol) {

      startTime = localModel_->broker_->subTreeTimer().getTime();

      int k(localModel_->MibSPar_->entry(MibSParams::maxNeighborhoodSize));

      if (k > 0 && 
        ((localSearchLb < 0 && localSearchUb < 0) ||
         (depth >= localSearchLb && depth <= localSearchUb))){
        foundSolution = findLowerLevelSolImprovingDirectionIC(uselessIneqs, lowerLevelSol, lpSol, 
                                                              static_cast<double>(k));
      } else {
        foundSolution = findLowerLevelSolImprovingDirectionIC(uselessIneqs, lowerLevelSol, lpSol);
      }

      endTime = localModel_->broker_->subTreeTimer().getTime();

      localModel_->cutStats.cpuMILP += endTime - startTime;

      localModel_->cutStats.MILPCalls++;

      if (foundSolution) {
        localModel_->cutStats.MILPSuccess++;
      }
    } else 
    if (!foundSolution &&
        improvingDirectionType == MibSImprovingDirectionTypeLocalSearch){
        // std::cout << "Depth: " << depth << " ";

        if ((localSearchLb < 0 && localSearchUb < 0) ||
            (depth >= localSearchLb && depth <= localSearchUb)){
            // std::cout << "Using Local search" << std::endl;
          foundSolution = findImprovingDirectionLocalSearch(uselessIneqs, lowerLevelSol, lpSol,
                                                   isTimeLimReached);
        } else {
          // std::cout << "Using Opt Solution" << std::endl;
          startTime = localModel_->broker_->subTreeTimer().getTime();

          foundSolution = findLowerLevelSolImprovingDirectionIC(uselessIneqs, lowerLevelSol, lpSol);

          endTime = localModel_->broker_->subTreeTimer().getTime();

          localModel_->cutStats.cpuMILP += endTime - startTime;

          localModel_->cutStats.MILPCalls++;

          if (foundSolution) {
            localModel_->cutStats.MILPSuccess++;
          }
        }
    }
 	        if (!foundSolution){
		    delete [] uselessIneqs;
		    delete [] lowerLevelSol;
		    goto TERM_INTERSECTIONCUT;
                }                   
		if(isTimeLimReached == true){
		    delete [] uselessIneqs;
		    delete [] lowerLevelSol;
		    goto TERM_INTERSECTIONCUT;
                }                   
		std::vector<std::vector<double> > rowTimesRays;
		intersectionFound = chooseImprovingDirection(extRay, isBasic, uselessIneqs, lowerLevelSol,
							     numStruct, numNonBasic, lpSol, alpha,
							     rowTimesRays);
		if (usePool && intersectionFound) {
		    updateImprovingDirectionPool(lowerLevelSol);
		}

          localModel_->cutStats.intersectionSuccess += intersectionFound;

	        delete [] uselessIneqs;
	        delete [] lowerLevelSol;
	        break;
	    }
	case MibSIntersectionCutHypercube:
	    if(shouldFindBestSol == true){
		isTimeLimReached = false;
		storeBestSolHypercubeIC(sol, bS->objVal_, isTimeLimReached);
		if(isTimeLimReached == true){
		    goto TERM_INTERSECTIONCUT;
		}
	    }
	    getAlphaHypercubeIC(extRay, numStruct, numNonBasic, alpha);
	    break;
	case MibSIntersectionCutTender:
	    if(shouldFindBestSol == true){
		storeBestSolTenderIC(sol, bS->objVal_);
	    }
	    getAlphaTenderIC(extRay, numNonBasic, alpha);
	    break;
	case MibSIntersectionCutHybrid:
	    if(shouldFindBestSol == true){
		storeBestSolTenderIC(sol, bS->objVal_);
	    }
	    getAlphaHypercubeIC(extRay, numStruct, numNonBasic, alpha);
	    break;
	case MibSIntersectionCutTypeNotSet:
		throw CoinError("Intersection cut type not set",
				"intersectionCuts", "MibSCutGenerator");
	}
	
	if(intersectionFound){
	    cnt = 0;
	    mult = 0;

	    double tmp(0.0);
	    double cutUb(-1.0);
	    double cutLb(-1 * solver->getInfinity());
	    double rowRhs;
	    int rowIndex;
	
	    double * tmpValsList = new double[numStruct];
	    CoinFillN(tmpValsList, numStruct, 0.0);
	
	    std::vector<int> indexList;
	    std::vector<double> valsList;
		    
	    for(i = 0; i < numCols; i++){
		if(isBasic[i] < 1){
		    if(alpha[cnt] >= 0){
			if (i < numStruct){
			    if((solver->isInteger(i)) && ((1/alpha[cnt]) - 1 > etol)){
				alpha[cnt] = 1.0;
			    }
			    tmpValsList[i] += (1/alpha[cnt]);
			}
			else{
			    rowIndex = i - numStruct;
			    switch(rowsense[rowIndex]){
			    case 'L':
				mult = 1;
				break;
			    case 'G':
				mult = -1;
				break;
			    case 'E':
				std::cout
				    << "MibS cannot currently handle equality constraints." << std::endl;
				abort();
				break;
			    case 'R':
				std::cout
				    << "MibS cannot currently handle range constraints." << std::endl;
				abort();
				break;
			    }
			    rowRhs = mult * solver->getRightHandSide()[rowIndex];
			    cutUb += rowRhs/alpha[cnt];
			    for(j = 0; j < numStruct; j++){
				tmp = mult * matrix->getCoefficient(rowIndex,j);
			        tmpValsList[j] += -1 * (tmp/alpha[cnt]);
			    }
			}
		    }
		    cnt ++;
		}
	    }

	    for (i = 0; i < numStruct; i++){
		if(cstat[i] == VAR_AT_LB){
		    if(fabs(colLb[i] - colUb[i]) < etol){
			if(colLb[i] > etol){
			    if(alpha[cnt] >= 0){
				cutUb += -1 * (colLb[i]/alpha[cnt]);
				tmpValsList[i] += 1/alpha[cnt];
			    }
			}
			else{
			    if(alpha[cnt] >= 0){
				tmpValsList[i] += -1 * (1/alpha[cnt]);
			    }
			}
			cnt ++;
		    }
		    else if(colLb[i] > etol){
			if(alpha[cnt] >= 0){
			    cutUb += -1 * (colLb[i]/alpha[cnt]);
			    tmpValsList[i] += 1/alpha[cnt];
			}
			cnt ++;
		    }
		}
		else if(cstat[i] == VAR_AT_UB){
		    if(alpha[cnt] >= 0){
			cutUb += colUb[i]/alpha[cnt];
			tmpValsList[i] += -1 * (1/alpha[cnt]);
		    }
		    cnt ++;
		}
	    }

	    for(i = 0; i < numStruct; i++){
		if(fabs(tmpValsList[i]) >= etol){
		    indexList.push_back(i);
		    valsList.push_back(-1*tmpValsList[i]);
		}
	    }

	    // Discard a cut that is numerically unsafe. In exact arithmetic
	    // the current solution violates an intersection cut by exactly
	    // one, but a cut computed from a tableau that contains earlier
	    // intersection cuts can have coefficients that grow geometrically
	    // from one pass to the next (they double at every pass at a node
	    // of IBLP-DEN2's milp_5_10_50_2310_5k). Such a cut ends up
	    // cutting off nothing in floating point and is generated again at
	    // every pass, so the node is never finished. Without a cut, the
	    // node is branched on instead, on a linking variable if the
	    // solution is integral. The same holds for a cut without
	    // coefficients: if the only blocked rays leave the bilevel free
	    // set very far away, all coefficients are below the tolerance.
	    double maxElem(0.0), minElem(ALPS_DBL_MAX), activity(0.0);
	    for(i = 0; i < (int) valsList.size(); i++){
		maxElem = CoinMax(maxElem, fabs(valsList[i]));
		minElem = CoinMin(minElem, fabs(valsList[i]));
		activity += valsList[i] * sol[indexList[i]];
	    }
	    if(valsList.empty() ||
	       (maxElem > MIBS_IC_MAX_DYNAMISM * minElem) ||
	       (activity - cutUb < MIBS_IC_MIN_REL_VIOLATION * maxElem)){
		localModel_->counterDiscardedIC_++;
	    }else{
		numCuts += addCut(conPool, cutLb, cutUb, indexList, valsList,
				  allowRemoveCut);
	    }

	    
	    delete [] tmpValsList;
	    indexList.clear();
	    valsList.clear();
	}

 TERM_INTERSECTIONCUT:
	solver->disableSimplexInterface();

	delete ws;
	delete [] lpSol;
	delete[] rstat;
	delete[] cstat;
	delete[] basicIndexTmp;
	delete[] basicIndex;
	delete[] isBasic;
	delete[] coef;
	
	return numCuts;
}

//#############################################################################
bool
MibSCutGenerator::findLowerLevelSolImprovingSolutionIC(double *uselessIneqs,
                                                       double *lowerLevelSol,
                                                       const double *sol)
{
    
    std::string feasCheckSolver(localModel_->MibSPar_->entry
				(MibSParams::feasCheckSolver));
    int maxThreadsLL(localModel_->MibSPar_->entry
		     (MibSParams::maxThreadsLL));
    int whichCutsLL(localModel_->MibSPar_->entry
		    (MibSParams::whichCutsLL));

    bool foundSolution(false);
    
    double timeLimit(localModel_->AlpsPar()->entry(AlpsParams::timeLimit));
    double remainingTime(0.0);

    bool getA2Matrix(false), getG2Matrix(false);
    OsiSolverInterface * oSolver = localModel_->solver();
    double infinity(oSolver->getInfinity());
    int i, j;
    int index(0), cntInt(0);
    double lObjVal(0.0);
    int uCols(localModel_->getUpperDim());
    int lCols(localModel_->getLowerDim());
    int lRows(localModel_->getLowerRowNum());
    int numBinCols(lRows);
    int newNumCols(lCols + numBinCols);
    int newNumRows(lRows + 1);
    double lObjSense(localModel_->getLowerObjSense());
    double *lObjCoeff(localModel_->getLowerObjCoeffs());
    int *lRowInd(localModel_->getLowerRowInd());
    int *uColInd(localModel_->getUpperColInd());
    int *lColInd(localModel_->getLowerColInd());
    double *origRowLb(localModel_->getOrigRowLb());
    double *origRowUb(localModel_->getOrigRowUb());
    double *origColLb(localModel_->getOrigColLb());
    double *origColUb(localModel_->getOrigColUb());
    const double *colLb(oSolver->getColLower());
    const double *colUb(oSolver->getColUpper());
    char *rowSense = localModel_->getOrigRowSense();

    CoinPackedVector row;
    CoinPackedVector addedRow;

    //stores A^2*x (x is the optimal first-level solution of relaxation)
    double *multA2XOpt = new double[lRows];
    //store max(A^2*lb(x), A^2*ub(x))
    double *multA2XMax = new double[lRows];

    double *optUpperSol = new double[uCols];
    double *upperColLb = new double[uCols];
    double *upperColUb = new double[uCols];
    
    CoinPackedMatrix * matrixA2 = 0;
    CoinPackedMatrix * matrixG2 = 0;
    CoinPackedMatrix * newMatrix = new CoinPackedMatrix(false, 0, 0);
    newMatrix->setDimensions(0, newNumCols);

    double *newRowLb = new double[newNumRows];
    double *newRowUb = new double[newNumRows];
    CoinZeroN(newRowLb, newNumRows);
    CoinZeroN(newRowUb, newNumRows);
    double *newColLb = new double[newNumCols];
    double *newColUb = new double[newNumCols];
    CoinZeroN(newColLb, newNumCols);
    CoinZeroN(newColUb, newNumCols);
    double *newObjCoeff = new double[newNumCols];
    CoinZeroN(newObjCoeff, newNumCols);
    int *integerVars = new int[newNumCols];
    CoinZeroN(integerVars, newNumCols);

    if(!localModel_->getA2Matrix()){
	getA2Matrix = true;
    }

    if(!localModel_->getG2Matrix()){
	getG2Matrix = true;
    }

    if((getA2Matrix) || (getG2Matrix)){
	getLowerMatrices(false, getA2Matrix, getG2Matrix);
    }

    //extracting optimal first-level solution of the relaxation problem and
    // the original bounds
    for(i = 0; i < uCols; i++){
	index = uColInd[i];
	optUpperSol[i] = sol[index];
	upperColLb[i] = colLb[index];
	upperColUb[i] = colUb[index];
    }

    matrixA2 = localModel_->getA2Matrix();
    matrixG2 = localModel_->getG2Matrix();

    matrixA2->times(optUpperSol, multA2XOpt);
    for(i = 0; i < lRows; i++){
       multA2XMax[i] = 0;
       for(j = 0; j < uCols; j++){
          multA2XMax[i] += CoinMax(upperColLb[j]*matrixA2->getCoefficient(i,j),
                                   upperColUb[j]*matrixA2->getCoefficient(i,j));
       }
    }

    //filling matrix of coefficients
    for(i = 0; i < lCols; i++){
	addedRow.insert(i, lObjCoeff[i] * lObjSense);
    }

    newMatrix->appendRow(addedRow);
    addedRow.clear();

    for(i = 0; i < lRows; i++){
	row = matrixG2->getVector(i);
	addedRow.append(row);
	//since linking vars are int, we are sure that multA2XOpt
	//is integer.
        // TKR: This is no longer true, now that we have fractional separation
	//value = floor(multA2XOpt[i] + 0.5);
	//addedRow.insert(i + lCols, value - multA2XMax[i]);
	addedRow.insert(i + lCols, multA2XOpt[i] - multA2XMax[i]);
	newMatrix->appendRow(addedRow);
	addedRow.clear();
    }

    //filling row bounds
    CoinFillN(newRowLb, newNumRows, -1 * infinity);
    for(i = 0; i < lCols; i++){
	index = lColInd[i];
	lObjVal += lObjCoeff[i] * sol[index];
    }
    newRowUb[0] = ceil(lObjVal * lObjSense - 1 - localModel_->etol_);

    assert(lObjVal - newRowUb[0] >= localModel_->etol_);

    for(i = 0; i < lRows; i++){
	index = lRowInd[i];
	if(rowSense[index] == 'L'){
	    newRowUb[i + 1] = origRowUb[index] - multA2XMax[i];
	}
	else if(rowSense[index] == 'G'){
	    newRowUb[i + 1] = -1 * origRowLb[index] - multA2XMax[i];
	}
	else{
	    assert(0);
	}
    }

    //filling col bounds
    for(i = 0; i < lCols; i++){
	newColLb[i] = origColLb[lColInd[i]];
	newColUb[i] = origColUb[lColInd[i]];
    }

    CoinFillN(newColLb + lCols, numBinCols, 0.0);
    CoinFillN(newColUb + lCols, numBinCols, 1.0);

    //filling objective coefficients
    CoinFillN(newObjCoeff + lCols, numBinCols, 1.0);

    //filling integer vars
    for(i = 0; i < lCols; i++){
	index = lColInd[i];
	if(oSolver->isInteger(index)){
	    integerVars[cntInt] = i;
	    cntInt ++;
	}
    }
    CoinIotaN(&integerVars[cntInt], numBinCols, lCols);
    cntInt += numBinCols;

    OsiSolverInterface * nSolver;

    if(feasCheckSolver == "Cbc"){
        nSolver = new OsiCbcSolverInterface();
    }else if (feasCheckSolver == "SYMPHONY"){
#ifdef COIN_HAS_SYMPHONY
	nSolver = new OsiSymSolverInterface();
#else
	throw CoinError("SYMPHONY chosen as solver, but it has not been enabled",
			"findLowerLevelSolImprovingSolutionIC", "MibSCutGenerator");
#endif
    }else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	nSolver = new OsiCpxSolverInterface();
#else
	throw CoinError("CPLEX chosen as solver, but it has not been enabled",
			"findLowerLevelSolImprovingSolutionIC", "MibsBilevel");
#endif
    }else{
	throw CoinError("Unknown solver chosen",
			"findLowerLevelSolImprovingSolutionIC", "MibsBilevel");
    }

    nSolver->loadProblem(*newMatrix, newColLb, newColUb,
			 newObjCoeff, newRowLb, newRowUb);

    nSolver->setInteger(integerVars, cntInt);
    nSolver->setObjSense(1); //1 min; -1 max
    nSolver->setHintParam(OsiDoReducePrint, true, OsiHintDo);

    remainingTime = timeLimit - localModel_->broker_->subTreeTimer().getTime();

    if(remainingTime <= localModel_->etol_){
        localModel_->setTimeLimitReached(); // YX: replace shouldPrune_ by timeout
    }
    else{
	remainingTime = CoinMax(remainingTime, 0.00);

	if(feasCheckSolver == "Cbc"){
	    dynamic_cast<OsiCbcSolverInterface *>
		(nSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
	}else if (feasCheckSolver == "SYMPHONY"){
#if COIN_HAS_SYMPHONY
	    sym_environment *env = dynamic_cast<OsiSymSolverInterface *>
		(nSolver)->getSymphonyEnvironment();
            sym_set_int_param(env, "use_hot_starts", FALSE);
	    sym_set_dbl_param(env, "time_limit", remainingTime);
	    sym_set_int_param(env, "do_primal_heuristic", FALSE);
            sym_set_int_param(env, "verbosity", -2);
            sym_set_int_param(env, "prep_level", -1);
            sym_set_int_param(env, "max_active_nodes", maxThreadsLL);
            sym_set_int_param(env, "tighten_root_bounds", FALSE);
            sym_set_int_param(env, "max_sp_size", 100);
            sym_set_int_param(env, "do_reduced_cost_fixing", FALSE);
	    if (whichCutsLL == 0){
		sym_set_int_param(env, "generate_cgl_cuts", FALSE);
	    }else{
		sym_set_int_param(env, "generate_cgl_gomory_cuts", GENERATE_DEFAULT);
	    }
	    if(whichCutsLL == 1){
		sym_set_int_param(env, "generate_cgl_knapsack_cuts",
				  DO_NOT_GENERATE);
	        sym_set_int_param(env, "generate_cgl_probing_cuts",
				  DO_NOT_GENERATE);
	        sym_set_int_param(env, "generate_cgl_clique_cuts",
				  DO_NOT_GENERATE);
		sym_set_int_param(env, "generate_cgl_twomir_cuts",
				  DO_NOT_GENERATE);
		sym_set_int_param(env, "generate_cgl_flowcover_cuts",
				  DO_NOT_GENERATE);
	    }
#endif
	}else if(feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	    nSolver->setHintParam(OsiDoReducePrint);
	    nSolver->messageHandler()->setLogLevel(0);
	    CPXENVptr cpxEnv =
		dynamic_cast<OsiCpxSolverInterface*>(nSolver)->getEnvironmentPtr();
	    assert(cpxEnv);
	    CPXsetintparam(cpxEnv, CPX_PARAM_SCRIND, CPX_OFF);
	    CPXsetintparam(cpxEnv, CPX_PARAM_THREADS, maxThreadsLL);
#endif
	}

	nSolver->branchAndBound();

        if((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
					       (dynamic_cast<OsiSymSolverInterface *>
						(nSolver)->getSymphonyEnvironment()))){
	    localModel_->setTimeLimitReached(); // YX: replace shouldPrune_ by timeout
	}
	else if(nSolver->isProvenOptimal()){
	    const double *optSol = nSolver->getColSolution();
	    CoinDisjointCopyN(optSol, lCols, lowerLevelSol);
	    CoinDisjointCopyN(optSol + lCols, numBinCols, uselessIneqs);
            //nSolver->writeLp("tmpp.lp");
            foundSolution = true;
	}
    }

    delete [] multA2XOpt;
    delete [] multA2XMax;
    delete [] optUpperSol;
    delete [] upperColLb;
    delete [] upperColUb;
    delete newMatrix;
    delete [] newRowLb;
    delete [] newRowUb;
    delete [] newColLb;
    delete [] newColUb;
    delete [] newObjCoeff;
    delete [] integerVars;
    delete nSolver;

    return foundSolution;
}
    
//#############################################################################
bool
MibSCutGenerator::getAlphaIC(const MibSRays &extRay, double* uselessIneqs,
			     double* lowerSolution, int numStruct, int numNonBasic,
			     const double* lpSol, std::vector<double> &alphaVec)
{
    bool intersectionFound(false);
    int i;
    int colIndex(0), rowIndex(0);
    double alpha(0.0), value(0.0);
    double etol(localModel_->etol_);
    int lRows(localModel_->getLowerRowNum());
    int numRows(lRows + 1);
    int numCols(localModel_->getNumCols());
    int uCols(localModel_->getUpperDim());
    int lCols(localModel_->getLowerDim());
    int *uColInd(localModel_->getUpperColInd());
    int *lColInd(localModel_->getLowerColInd());
    int *lRowInd(localModel_->getLowerRowInd());
    double *origRowLb(localModel_->getOrigRowLb());
    double *origRowUb(localModel_->getOrigRowUb());
    char *rowSense = localModel_->getOrigRowSense();
    double *lObjCoeffs(localModel_->getLowerObjCoeffs());
    double objSense(localModel_->getLowerObjSense());
    bool getA2Matrix(false), getG2Matrix(false);
    
    if(localModel_->getA2Matrix() == NULL){
	getA2Matrix = true;
    }

    if(localModel_->getG2Matrix() == NULL){
	getG2Matrix = true;
    }

    if((getA2Matrix) || (getG2Matrix)){
	getLowerMatrices(false, getA2Matrix, getG2Matrix);
    }
    
    CoinPackedMatrix *matrixA2 = localModel_->getA2Matrix();
    CoinPackedMatrix *matrixG2 = localModel_->getG2Matrix();

    double *ray= new double[numCols];
    CoinZeroN(ray, numCols);
    double *rhs = new double[numRows];
    CoinZeroN(rhs, numRows);
    double *optUpperSol = new double[uCols];
    CoinZeroN(optUpperSol, uCols);
    //stores A^2*x (x is the optimal first-level solution of relaxation)
    double *multA2XOpt = new double[lRows];
    //Stores G^2*lowerSolution
    double *multG2LSol = new double[lRows];

    //extracting optimal first-level solution of the relaxation problem
    for(i = 0; i < uCols; i++){
	colIndex = uColInd[i];
	optUpperSol[i] = lpSol[colIndex];
    }

    matrixA2->times(optUpperSol, multA2XOpt);
    matrixG2->times(lowerSolution, multG2LSol);

    for(i = 0; i < lRows; i++){
	rowIndex = lRowInd[i];
	if(rowSense[rowIndex] == 'L'){
	    value = origRowUb[rowIndex];
	}
	else{
	    value = -1 * origRowLb[rowIndex];
	}
	rhs[i] = value + 1 - multG2LSol[i] - multA2XOpt[i];
    }

    for(i = 0; i < lCols; i++){
	colIndex = lColInd[i];
	rhs[lRows] += objSense * lObjCoeffs[i] * (lpSol[colIndex] - lowerSolution[i]);
    }

    for (i = 0; i < numNonBasic; i++){
	extRay.toDense(i, ray);
	alpha = solveModelIC(uselessIneqs, ray, rhs, numNonBasic);
	alphaVec[i] = alpha;
	if(alpha > -1 * etol){
	    intersectionFound = true;
	}
    }

    delete [] ray;
    delete [] rhs;
    delete [] optUpperSol;
    delete [] multA2XOpt;
    delete [] multG2LSol;

    return intersectionFound;

}

//#############################################################################
double
MibSCutGenerator::solveModelIC(double *uselessIneqs, double *ray, double *rhs,
			       int numNonBasic)
{
    bool isUnbounded(true);
    int i;
    double value(0.0);
    double alphaUb(localModel_->solver()->getInfinity()), alpha(0.0);
    double etol(localModel_->etol_);
    int uCols(localModel_->getUpperDim());
    int lCols(localModel_->getLowerDim());
    int lRows(localModel_->getLowerRowNum());
    int numRows(lRows + 1);
    int *uColInd(localModel_->getUpperColInd());
    int *lColInd(localModel_->getLowerColInd());
    double *lObjCoeffs(localModel_->getLowerObjCoeffs());
    double objSense(localModel_->getLowerObjSense());
    CoinPackedMatrix *matrixA2 = localModel_->getA2Matrix();
    
    double * coeff = new double[numRows];
    CoinFillN(coeff, numRows, 0.0);
    double *upperRay = new double[uCols];

    //extract the upper component of ray
    for(i = 0; i < uCols; i++){
	upperRay[i] = ray[uColInd[i]];
    }

    matrixA2->times(upperRay, coeff);

    for(i = 0; i < lCols; i++){
	coeff[lRows] += -1 * objSense * lObjCoeffs[i] * ray[lColInd[i]];
    }

    for(i = 0; i < numRows-1; i++){
	if(((uselessIneqs) && (uselessIneqs[i] > 0.5)) ||
	   (!uselessIneqs)){
	    if(coeff[i] > etol){
		value = rhs[i]/coeff[i];
		if(alphaUb - value > etol){
		    alphaUb = value;
		    isUnbounded = false;
		}
	    }
	}
    }

    if(coeff[lRows] > etol){
	value = rhs[lRows]/coeff[lRows];
	if(alphaUb - value > etol){
	    alphaUb = value;
	    isUnbounded = false;
	}
    }

    //assert(alphaUb >= 0);

    if(isUnbounded == false){
	alpha = alphaUb;
    }
    else{
	alpha = -1;
    }

    delete [] coeff;
    delete [] upperRay;

    return alpha;
}

//#############################################################################
bool
MibSCutGenerator::findLowerLevelSolImprovingDirectionIC(double *uselessIneqs, double *lowerLevelSol,
						double* lpSol, double k)
{
    std::string feasCheckSolver(localModel_->MibSPar_->entry
				(MibSParams::feasCheckSolver));
    int maxThreadsLL(localModel_->MibSPar_->entry
		     (MibSParams::maxThreadsLL));
    int whichCutsLL(localModel_->MibSPar_->entry
		    (MibSParams::whichCutsLL));
    double timeLimit(localModel_->AlpsPar()->entry(AlpsParams::timeLimit));
    double etol(localModel_->etol_);
    double remainingTime(0.0);
    bool foundSolution = false;
    
    OsiSolverInterface *oSolver = localModel_->solver();
    double infinity(oSolver->getInfinity());
    bool getA2G2Matrix(false), getG2Matrix(false);
    bool solErr(true);
    int i;
    int rowIndex(0), colIndex(0), cntInt(0);
    double rhs(0.0), value(0.0);
    int lCols(localModel_->getLowerDim());
    int lRows(localModel_->getLowerRowNum());
    int numContCols(lRows + 2 * lCols);
    int newNumCols(lCols + numContCols);
    int newNumRows(2 * lRows + 2 * lCols + 1);
    double lObjSense(localModel_->getLowerObjSense());
    double *lObjCoeff(localModel_->getLowerObjCoeffs());
    int *lColInd(localModel_->getLowerColInd());
    int *lRowInd(localModel_->getLowerRowInd());
    double *origRowLb(localModel_->getOrigRowLb());
    double *origRowUb(localModel_->getOrigRowUb());
    double *origColLb(localModel_->getOrigColLb());
    double *origColUb(localModel_->getOrigColUb());
    char *origRowSense(localModel_->getOrigRowSense());
    CoinPackedMatrix origMatrix = *localModel_->getOrigConstCoefMatrix();

    CoinShallowPackedVector origRow;
    CoinPackedVector row;
    CoinPackedVector addedRow;

    //store A^2*x + G^2*y((x,y) is the optimal solution of relaxation)
    double *lCoeffsTimesLpSol = new double[lRows];

    origMatrix.reverseOrdering();
    
    if(!localModel_->getLowerConstCoefMatrix()){
	getA2G2Matrix = true;
    }

    if(!localModel_->getG2Matrix()){
	getG2Matrix = true;
    }

    if((getA2G2Matrix) || (getG2Matrix)){
	getLowerMatrices(getA2G2Matrix, false, getG2Matrix);
    }

    CoinPackedMatrix *matrixA2G2 = localModel_->getLowerConstCoefMatrix();
    
    //filling ImprovingDirectionICSolver_
    if(!ImprovingDirectionICSolver_){
	CoinPackedMatrix * newMatrix = new CoinPackedMatrix(false, 0, 0);
	newMatrix->setDimensions(0, newNumCols);
	CoinPackedMatrix *matrixG2 = localModel_->getG2Matrix();
	// Otherwise, the matrix is copied for every row that is added
	newMatrix->reserve(newNumRows, 2 * matrixG2->getNumElements() + lRows + 5 * lCols);
	double *newRowLb = new double[newNumRows];
	double *newRowUb = new double[newNumRows];
	CoinZeroN(newRowLb, newNumRows);
	CoinZeroN(newRowUb, newNumRows);
	double *newColLb = new double[newNumCols];
	double *newColUb = new double[newNumCols];
	CoinZeroN(newColLb, newNumCols);
	CoinZeroN(newColUb, newNumCols);
	double *newObjCoeff = new double[newNumCols];
	CoinZeroN(newObjCoeff, newNumCols);
	int *integerVars = new int[lCols];
	CoinZeroN(integerVars, lCols);
	
	for(i = 0; i < lCols; i++){
	    addedRow.insert(i, lObjCoeff[i] * lObjSense);
	}
	newMatrix->appendRow(addedRow);
        addedRow.clear();

	for(i = 0; i < lRows; i++){
	origRow = matrixG2->getVector(i);
	addedRow = origRow;
	newMatrix->appendRow(addedRow);
	addedRow.insert(i + lCols, -1.00);
	newMatrix->appendRow(addedRow);
	addedRow.clear();
	}

	colIndex = lCols + lRows;
	for(i = 0; i < lCols; i++){
	    addedRow.insert(i, 1.00);
	    addedRow.insert(colIndex + i, -1.00);
	    newMatrix->appendRow(addedRow);
	    addedRow.clear();
	}

	colIndex = 2 * lCols + lRows;
	for(i = 0; i < lCols; i++){
	    addedRow.insert(i, -1.00);
	    addedRow.insert(colIndex + i, -1.00);
	    newMatrix->appendRow(addedRow);
	    addedRow.clear();
	}

	//filling row bounds
	CoinFillN(newRowLb, newNumRows, -1 * infinity);

	//filling col bounds
	CoinFillN(newColUb, newNumCols, infinity);
        for(i = 0; i < lCols; i++){
	    colIndex = lColInd[i];
	    newColLb[i] = origColLb[colIndex] - lpSol[colIndex];
	    newColUb[i] = origColUb[colIndex] - lpSol[colIndex];
	    if(origColUb[colIndex] >  (infinity/10)){
	      newColUb[i] = infinity;
	    }
	}

	//filling objective coeffs
	CoinFillN(newObjCoeff + lCols, numContCols, 1.0);

	//filling integer vars
	for(i = 0; i < lCols; i++){
	    colIndex = lColInd[i];
	    if(oSolver->isInteger(colIndex)){
		integerVars[cntInt] = i;
		cntInt ++;
	    }
	}

	if(feasCheckSolver == "Cbc"){
	    ImprovingDirectionICSolver_ = new OsiCbcSolverInterface();
	}else if (feasCheckSolver == "SYMPHONY"){
#ifdef COIN_HAS_SYMPHONY
	    ImprovingDirectionICSolver_ = new OsiSymSolverInterface();
#else
	    throw CoinError("SYMPHONY chosen as solver, but it has not been enabled",
			    "findLowerLevelSolImprovingDirectionIC", "MibSCutGenerator");
#endif
	}else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	    ImprovingDirectionICSolver_ = new OsiCpxSolverInterface();
#else
	    throw CoinError("CPLEX chosen as solver, but it has not been enabled",
			    "findLowerLevelSolImprovingDirectionIC", "MibSCutGenerator");
#endif
	}else{
	    throw CoinError("Unknown solver chosen",
			    "findLowerLevelSolImprovingDirectionIC", "MibSCutGenerator");
	}

	ImprovingDirectionICSolver_->loadProblem(*newMatrix, newColLb, newColUb,
					 newObjCoeff, newRowLb, newRowUb);

	ImprovingDirectionICSolver_->setInteger(integerVars, cntInt);
        ImprovingDirectionICSolver_->setObjSense(1); //1 min; -1 max
        ImprovingDirectionICSolver_->setHintParam(OsiDoReducePrint, true, OsiHintDo);

	delete newMatrix;
	delete [] newRowLb;
	delete [] newRowUb;
	delete [] newColLb;
	delete [] newColUb;
	delete [] newObjCoeff;
	delete [] integerVars;
    }

    OsiSolverInterface *nSolver = ImprovingDirectionICSolver_;

    matrixA2G2->times(lpSol, lCoeffsTimesLpSol);

    //modifying row bounds
    nSolver->setRowUpper(0, -1);
    for(i = 0; i < lRows; i++){
	rowIndex = lRowInd[i];
	if(origRowSense[rowIndex] == 'G'){
	    rhs = -1 * origRowLb[rowIndex];
	}
	else{
	    rhs = origRowUb[rowIndex];
	}
  
	nSolver->setRowUpper(2 * i + 1, rhs - lCoeffsTimesLpSol[i]);
    }

    //modifying col bounds
    for(i = 0; i < lCols; i++){
	colIndex = lColInd[i];
	value = lpSol[colIndex];
  // feb223: w = 0 should be always a feasible direction
	nSolver->setColLower(i, CoinMin(ceil(origColLb[colIndex] - value -
                                      localModel_->etol_), 0.0));
  nSolver->setColUpper(i, CoinMax(floor(origColUb[colIndex] - value +
                                localModel_->etol_), 0.0));
    }
  // nSolver->setColLower(i, ceil(origColLb[colIndex] - value -
  //                                     localModel_->etol_));
  // nSolver->setColUpper(i, floor(origColUb[colIndex] - value +
  //                               localModel_->etol_));
  //  }

  if (k > localModel_->etol_){
    // Add ||w||_1 <= k
    colIndex = lCols + lRows;
    for(i = 0; i < 2 * lCols; i++){
      addedRow.insert(colIndex + i, 1.00);
    }
    nSolver->addRow(addedRow, -infinity, k);
    addedRow.clear();
  }

    remainingTime = timeLimit - localModel_->broker_->subTreeTimer().getTime();
    remainingTime = CoinMax(remainingTime, 5.00);

    if(feasCheckSolver == "Cbc"){
	        dynamic_cast<OsiCbcSolverInterface *>
		    (nSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
    }else if (feasCheckSolver == "SYMPHONY"){
#if COIN_HAS_SYMPHONY
	        sym_environment *env = dynamic_cast<OsiSymSolverInterface *>
		    (nSolver)->getSymphonyEnvironment();
		sym_set_int_param(env, "use_hot_starts", FALSE);
		sym_set_dbl_param(env, "time_limit", remainingTime);
		sym_set_int_param(env, "do_primal_heuristic", FALSE);
		sym_set_int_param(env, "verbosity", -2);
		sym_set_int_param(env, "prep_level", -1);
		sym_set_int_param(env, "max_active_nodes", maxThreadsLL);
		sym_set_int_param(env, "tighten_root_bounds", FALSE);
		sym_set_int_param(env, "max_sp_size", 100);
		sym_set_int_param(env, "do_reduced_cost_fixing", FALSE);
		if (whichCutsLL == 0){
		    sym_set_int_param(env, "generate_cgl_cuts", FALSE);
		}else{
		    sym_set_int_param(env, "generate_cgl_gomory_cuts", GENERATE_DEFAULT);
		    sym_set_int_param(env, "generate_cgl_twomir_cuts",
				      DO_NOT_GENERATE);
		}
		if(whichCutsLL == 1){
		    sym_set_int_param(env, "generate_cgl_knapsack_cuts",
				      DO_NOT_GENERATE);
		    sym_set_int_param(env, "generate_cgl_probing_cuts",
				      DO_NOT_GENERATE);
		    sym_set_int_param(env, "generate_cgl_clique_cuts",
				      DO_NOT_GENERATE);
		    sym_set_int_param(env, "generate_cgl_twomir_cuts",
				      DO_NOT_GENERATE);
		    sym_set_int_param(env, "generate_cgl_flowcover_cuts",
				      DO_NOT_GENERATE);
		}
#endif

    }else if(feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	nSolver->setHintParam(OsiDoReducePrint);
	nSolver->messageHandler()->setLogLevel(0);
	        CPXENVptr cpxEnv =
		    dynamic_cast<OsiCpxSolverInterface*>(nSolver)->getEnvironmentPtr();
		assert(cpxEnv);
		CPXsetintparam(cpxEnv, CPX_PARAM_SCRIND, CPX_OFF);
		CPXsetintparam(cpxEnv, CPX_PARAM_THREADS, maxThreadsLL);
#endif
    }

    // nSolver->writeLp("water");
    nSolver->branchAndBound();

    if (k > localModel_->etol_){
      // delete row ||w||_1 <= k
      int numRows = nSolver->getNumRows() - 1;
      nSolver->deleteRows(1, &(numRows));
    }

    if(((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
					   (dynamic_cast<OsiSymSolverInterface *>
					    (nSolver)->getSymphonyEnvironment())))
       || (timeLimit - localModel_->broker_->subTreeTimer().getTime() < 3)){
        localModel_->isImprovingDirectionProblemSolved = false;
        localModel_->setTimeLimitReached(); // YX: replace shouldPrune_ by timeout
    }
    else if(nSolver->isProvenOptimal()){
      
      localModel_->isImprovingDirectionProblemSolved = true;

      const double *optSol = nSolver->getColSolution();
      CoinDisjointCopyN(optSol, lCols, lowerLevelSol);
      // YX: numerical issue; skip if the lowerLevelSol found is all zero
      for(i = 0; i < lCols; i++){
        if(fabs(lowerLevelSol[i]) > etol){
          solErr = false;
          break;
        }
      }
      if(!solErr){
        CoinDisjointCopyN(optSol + lCols, numContCols, uselessIneqs);
        foundSolution = true;
      }
    }
    else if (nSolver->isProvenPrimalInfeasible()){
      // feb223
      // when using ImprovingDirectionOracle infeasibility here
      // means that the current solution is bilevel feasible (if integral)
      // This holds only without the row ||w||_1 <= k: with it,
      // infeasibility shows only that no improving direction is that short
      if (k <= localModel_->etol_){
        localModel_->isImprovingDirectionProblemSolved = true;
      }
    }
    else{
      //this case should not happen when we use intersection cut for removing
	//the optimal solution of relaxation which satisfies integrality requirements
	// std::cout << "iteration = " << localModel_->countIteration_ << std::endl;
	// std::cout << "remaining time = " << remainingTime << std::endl;
	// std::cout << "current time = " << timeLimit - localModel_->broker_->subTreeTimer().getTime() << std::endl;
	// throw CoinError("The MIP which is solved for ImprovingDirectionIC, cannot be infeasible!",
	// 		"findLowerLevelSolImprovingDirectionIC", "MibSCutGenerator");
    }

    int branchPar = localModel_->MibSPar_->entry(MibSParams::branchStrategy);

    if (k > localModel_->etol_ && !foundSolution && 
     (((branchPar == MibSBranchingStrategyLinking) && 
       (localModel_->bS_->isLinkVarsFixed_)) ||
      ((branchPar == MibSBranchingStrategyFractional))) && 
       (localModel_->bS_->isIntegral_)){
      // This point MUST be separated, so solve the full MILP
      localModel_->isImprovingDirectionProblemSolved = false;
      foundSolution = findLowerLevelSolImprovingDirectionIC(uselessIneqs, 
                                                            lowerLevelSol,
                                                            lpSol);
    } else {
      localModel_->isCutGenerationDone = true;
      localModel_->improvingDirectionFound = foundSolution;
    }
    
    delete [] lCoeffsTimesLpSol;
    return foundSolution;
}

//#############################################################################
bool
MibSCutGenerator::getAlphaImprovingDirectionIC(const MibSRays &extRay, double *uselessIneqs,
				       double* lowerSolution, int numStruct,
				       int numNonBasic, double* lpSol,
				       std::vector<double> &alphaVec,
				       std::vector<std::vector<double> > &rowTimesRays)
{
    int i, j;
    int cntRows(0), rowIndex(0), colIndex(0);
    double value(0.0);
    double etol(localModel_->etol_);
    double infinity(localModel_->solver()->getInfinity());
    double alphaUb(infinity);
    bool isUnbounded(true), intersectionFound(false);
    int numCols(localModel_->getNumCols());
    int lCols(localModel_->getLowerDim());
    int lRows(localModel_->getLowerRowNum());
    int sizeRhs(lRows + 2 * lCols);
    int *lColInd(localModel_->getLowerColInd());
    int *lRowInd(localModel_->getLowerRowInd());
    double *origRowLb(localModel_->getOrigRowLb());
    double *origRowUb(localModel_->getOrigRowUb());
    double *origColLb(localModel_->getOrigColLb());
    double *origColUb(localModel_->getOrigColUb());
    char *origRowSense(localModel_->getOrigRowSense());
    double *rhs = new double[sizeRhs];
    CoinZeroN(rhs, sizeRhs);

    //store A^2*x + G^2*y((x,y) is the optimal solution of relaxation)
    double *lCoeffsTimesLpSol = new double[lRows];

    //store G^2*deltaY
    double *G2TimeslSol = new double[lRows];

    CoinPackedMatrix *matrixA2G2 = localModel_->getLowerConstCoefMatrix();
    CoinPackedMatrix *matrixG2 = localModel_->getG2Matrix();
    assert(!matrixA2G2->isColOrdered());

    matrixA2G2->times(lpSol, lCoeffsTimesLpSol);
    matrixG2->times(lowerSolution, G2TimeslSol);

    for(i = 0; i < lRows; i++){
	rowIndex = lRowInd[i];
	if(origRowSense[rowIndex] == 'L'){
	    rhs[i] = origRowUb[rowIndex] + 1 - G2TimeslSol[i] -
		lCoeffsTimesLpSol[i];
	}
	else if(origRowSense[rowIndex] == 'G'){
	    rhs[i] = -1 * origRowLb[rowIndex] + 1 - G2TimeslSol[i] -
		lCoeffsTimesLpSol[i];
	}
	else{
	    assert(0);
	}
    }

    cntRows = lRows;
    for(i = 0; i < lCols; i++){
	colIndex = lColInd[i];
	value = lpSol[colIndex];
	rhs[cntRows + i] = origColUb[colIndex] + 1 - lowerSolution[i] - value;
	if(origColUb[colIndex] > (infinity/10)){
	  rhs[cntRows + i] = infinity;
	}
	rhs[cntRows + lCols + i] = -1 * origColLb[colIndex] + 1 +
	    lowerSolution[i] + value;
    }

    for(i = 0; i < sizeRhs - lCols; i++){
       assert(rhs[i] > 0);
    }
	
    /** Constraints that define the bilevel free set **/
    std::vector<int> setRows;
    for(j = 0; j < sizeRhs; j++){
	if((uselessIneqs[j] > etol) && (rhs[j] < (infinity/10))){
	    setRows.push_back(j);
	}
    }

    /** Their products with the extreme rays, unless already computed **/
    // Position of each column in the support of the rays, or -1
    std::vector<int> supportPos(numCols, -1);
    for(i = 0; i < extRay.getNumSupport(); i++){
	supportPos[extRay.getSupport()[i]] = i;
    }
    const double *elements = matrixA2G2->getElements();
    const int *indices = matrixA2G2->getIndices();
    rowTimesRays.resize(sizeRhs);
    for(size_t s = 0; s < setRows.size(); s++){
	j = setRows[s];
	std::vector<double> &products = rowTimesRays[j];
	if(!products.empty()){
	    continue;
	}
	products.resize(numNonBasic);
	for(i = 0; i < numNonBasic; i++){
	    const double *values = extRay.getSupportValues(i);
	    const int ownIndex = extRay.getOwnIndex(i);
	    const double ownValue = extRay.getOwnValue(i);
	    auto entry = [&](int col){
		return (col == ownIndex) ? ownValue :
		    ((supportPos[col] >= 0) ? values[supportPos[col]] : 0.0);
	    };
	    if(j < lRows){
		// Same order of summation as CoinPackedMatrix::times()
		value = 0.0;
		for(CoinBigIndex q = matrixA2G2->getVectorFirst(j);
		    q < matrixA2G2->getVectorLast(j); q++){
		    value += entry(indices[q]) * elements[q];
		}
		products[i] = value;
	    }
	    else if(j < lRows + lCols){
		products[i] = entry(lColInd[j - lRows]);
	    }
	    else{
		products[i] = -1 * entry(lColInd[j - lRows - lCols]);
	    }
	}
    }

    /** Step length along each ray **/
    for(i = 0; i < numNonBasic; i++){
	alphaUb = infinity;
	isUnbounded = true;
	for(size_t s = 0; s < setRows.size(); s++){
	    j = setRows[s];
	    const double coeff = rowTimesRays[j][i];
	    if(coeff > etol){
		value = rhs[j]/coeff;
		if(alphaUb - value > etol){
		    alphaUb = value;
		    isUnbounded = false;
		}
	    }
	}
	assert(alphaUb >= 0);
	if(isUnbounded == false){
	    alphaVec[i] = alphaUb;
	    intersectionFound = true;
	}
	else{
	    alphaVec[i] = -1;
	}
    }

    if(intersectionFound == false){
	localModel_->bS_->shouldPrune_ = true;
    }
	

    delete [] rhs;
    delete [] lCoeffsTimesLpSol;
    delete [] G2TimeslSol;

    return intersectionFound;

}

//#############################################################################
void
MibSCutGenerator::storeBestSolHypercubeIC(const double* lpSol, double optLowerObj,
					  bool &isTimeLimReached)
{

    int maxThreadsLL(localModel_->MibSPar_->entry
		     (MibSParams::maxThreadsLL));
    int whichCutsLL(localModel_->MibSPar_->entry
		    (MibSParams::whichCutsLL));
    std::string feasCheckSolver(localModel_->MibSPar_->entry
				(MibSParams::feasCheckSolver));
    double timeLimit(localModel_->AlpsPar()->entry(AlpsParams::timeLimit));
    double remainingTime(0.0);
    
    OsiSolverInterface * oSolver = localModel_->solver();
    MibSBilevel *bS = localModel_->bS_;
    int i(0), index(0);
    int numCols(oSolver->getNumCols());
    int uN(localModel_->getUpperDim());
    int lN(localModel_->getLowerDim());
    double objVal(0.0);
    //double startTimeUB(0.0);
    int * varType = localModel_->getVarType();
    int * uColInd = localModel_->getUpperColInd();
    
    int useLinkingSolutionPool(localModel_->MibSPar_->entry
		   (MibSParams::useLinkingSolutionPool));

    std::vector<double> linkSol;
    for(i = 0; i < uN; i++){
      index = uColInd[i];
      if(varType[index] == MibSVarLinking){
        linkSol.push_back(lpSol[index]);
      }
    }
    
    OsiSolverInterface *UBSolver;
    
    if(bS->UBSolver_){
	bS->UBSolver_ = bS->setUpUBModel(localModel_->getSolver(), optLowerObj, false);
    }
    else{
	bS->UBSolver_ = bS->setUpUBModel(localModel_->getSolver(), optLowerObj, true);
    }

    UBSolver = bS->UBSolver_;

    remainingTime = timeLimit - localModel_->broker_->subTreeTimer().getTime();

    if(remainingTime <= localModel_->etol_){
        isTimeLimReached = true;
        localModel_->setTimeLimitReached(); // YX: replace shouldPrune_ by timeout
    }
    else{
	remainingTime = CoinMax(remainingTime, 0.00);

	if (feasCheckSolver == "Cbc"){
	    dynamic_cast<OsiCbcSolverInterface *>
		(UBSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
	}else if (feasCheckSolver == "SYMPHONY"){
#if COIN_HAS_SYMPHONY
	    //dynamic_cast<OsiSymSolverInterface *>
	    // (lSolver)->setSymParam("prep_level", -1);

	    sym_environment *env = dynamic_cast<OsiSymSolverInterface *>
		(UBSolver)->getSymphonyEnvironment();
            sym_set_int_param(env, "use_hot_starts", FALSE);
	    sym_set_dbl_param(env, "time_limit", remainingTime);
	    sym_set_int_param(env, "do_primal_heuristic", FALSE);
	    sym_set_int_param(env, "verbosity", -2);
	    sym_set_int_param(env, "prep_level", -1);
	    sym_set_int_param(env, "max_active_nodes", maxThreadsLL);
	    sym_set_int_param(env, "tighten_root_bounds", FALSE);
	    sym_set_int_param(env, "max_sp_size", 100);
	    sym_set_int_param(env, "do_reduced_cost_fixing", FALSE);
	    if (whichCutsLL == 0){
		sym_set_int_param(env, "generate_cgl_cuts", FALSE);
	    }else{
		sym_set_int_param(env, "generate_cgl_gomory_cuts", GENERATE_DEFAULT);
	    }
	    if (whichCutsLL == 1){
		sym_set_int_param(env, "generate_cgl_knapsack_cuts",
				  DO_NOT_GENERATE);
		sym_set_int_param(env, "generate_cgl_probing_cuts",
				  DO_NOT_GENERATE);
	        sym_set_int_param(env, "generate_cgl_clique_cuts",
			          DO_NOT_GENERATE);
	        sym_set_int_param(env, "generate_cgl_twomir_cuts",
			          DO_NOT_GENERATE);
	        sym_set_int_param(env, "generate_cgl_flowcover_cuts",
			          DO_NOT_GENERATE);
	    }
#endif
	}else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	    UBSolver->setHintParam(OsiDoReducePrint);
	    UBSolver->messageHandler()->setLogLevel(0);
	    CPXENVptr cpxEnv =
		dynamic_cast<OsiCpxSolverInterface*>(UBSolver)->getEnvironmentPtr();
	    assert(cpxEnv);
	    CPXsetintparam(cpxEnv, CPX_PARAM_SCRIND, CPX_OFF);
	    CPXsetintparam(cpxEnv, CPX_PARAM_THREADS, maxThreadsLL);
#endif
	}

	//startTimeUB = localModel_->broker_->subTreeTimer().getTime(); 
        UBSolver->branchAndBound();
        //This time is being double-counted, since it is also included in cut
        //generation
        //localModel_->timerUB_ += localModel_->broker_->subTreeTimer().getTime() - startTimeUB;
        localModel_->counterUB_ ++;

        if((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
					       (dynamic_cast<OsiSymSolverInterface *>
						(UBSolver)->getSymphonyEnvironment()))){
            isTimeLimReached = true;
            localModel_->setTimeLimitReached(); // YX: replace shouldPrune_ by timeout
	}
	else if(UBSolver->isProvenOptimal()){
	    MibSSolution *mibsSol = new MibSSolution(numCols,
						     UBSolver->getColSolution(),
						     UBSolver->getObjValue(),
						     localModel_);

	    localModel_->storeSolution(BlisSolutionTypeHeuristic, mibsSol);
	
	    objVal = UBSolver->getObjValue() * localModel_->solver()->getObjSense();
	}
	else{
	    objVal = 10000000;
	}
    }

    if((useLinkingSolutionPool) && (isTimeLimReached == false)){
	//Add to linking solution pool
	//localModel_->it = localModel_->seenLinkingSolutions.find(linkSol);
	//localModel_->it->second.tag = MibSSetETagUBIsSolved;
	//localModel_->it->second.UBObjVal1 = objVal;
	localModel_->bS_->tagInSeenLinkingPool_ = MibSLinkingPoolTagUBIsSolved;
	localModel_->seenLinkingSolutions[linkSol].tag = MibSLinkingPoolTagUBIsSolved;
	localModel_->seenLinkingSolutions[linkSol].UBObjValue = objVal;   
	if(UBSolver->isProvenOptimal()){
	    localModel_->seenLinkingSolutions[linkSol].UBSolution.clear();
	    //localModel_->it->second.UBSol1.clear();
	    const double * valuesUB = UBSolver->getColSolution();
	    for(i = 0; i < uN + lN; i++){
		//localModel_->it->second.UBSol1.push_back(valuesUB[i]);
		localModel_->seenLinkingSolutions[linkSol].UBSolution.push_back(valuesUB[i]);
	    }
	}
    }
}

//#############################################################################
void
MibSCutGenerator::getAlphaHypercubeIC(const MibSRays &extRay, int numStruct, int numNonBasic,
				      std::vector<double> &alphaVec)
{
    int * varType = localModel_->getVarType();
    double etol(localModel_->etol_);

    int i(0), j(0), k(0);
    int mult(0);
    double coeff(0.0), tmp(0.0);
    int numSupport(extRay.getNumSupport());
    const int *support = extRay.getSupport();
    const double *rayValues = NULL;

    // Only the basic structural variables and the variable a ray belongs to
    // have nonzero entries in the ray
    for(i = 0; i < numNonBasic; i++){
	alphaVec[i] = -1;
	rayValues = extRay.getSupportValues(i);
	for(k = 0; k <= numSupport; k++){
	    if(k < numSupport){
		j = support[k];
		coeff = rayValues[k];
	    }
	    else{
		j = extRay.getOwnIndex(i);
		if(j < 0){
		    break;
		}
		coeff = extRay.getOwnValue(i);
	    }
	    if(varType[j] == MibSVarLinking){
	        if(coeff > etol){
		    mult = 1;
		}
	        else if(coeff < -1*etol){
		    mult = -1;
		}
	        if(fabs(coeff) > etol){
		    tmp = (mult/coeff);
		    if(alphaVec[i] < 0){
			alphaVec[i] = tmp;
		    }
		    else if(alphaVec[i] > tmp){
			alphaVec[i] = tmp;
		    }
		}
	    }
	}
    }
}

//#############################################################################
void
MibSCutGenerator::storeBestSolTenderIC(const double* lpSol, double optLowerObj)
{

    std::string feasCheckSolver =
	localModel_->MibSPar_->entry(MibSParams::feasCheckSolver);
    
    OsiSolverInterface * oSolver = localModel_->solver();
    const CoinPackedMatrix * matrix = oSolver->getMatrixByRow();
    MibSBilevel *bS = localModel_->bS_;

    int numCols(oSolver->getNumCols());
    int uCols(localModel_->getUpperDim());
    int lCols(localModel_->getLowerDim());
    int lRows(localModel_->getLowerRowNum());
    int origNumRows(oSolver->getNumRows());
    double uObjSense(1);
    double lObjSense(localModel_->getLowerObjSense());
    double etol(localModel_->etol_);
    int * uColIndices = localModel_->getUpperColInd();
    int * lColIndices = localModel_->getLowerColInd();
    int * lRowIndices = localModel_->getLowerRowInd();
    int * varType = localModel_->getVarType();
    const double * uObjCoeffs = oSolver->getObjCoefficients();
    double * lObjCoeffs = localModel_->getLowerObjCoeffs();
    double * colUb = new double[numCols];
    double * colLb = new double[numCols];

    int * withULVar = new int[lRows]();
    double tmp(0.0);

    int i(0), j(0), indexRow(0), indexCol(0);
    int withULVarSize(0), intCnt(0), pos(0), cnt(0);

    //Get LL constraints in which UL variables participate
    for(i = 0; i < lRows; i++){
	indexRow = lRowIndices[i];
	for(j = 0; j < uCols; j++){
	    indexCol = uColIndices[j];
	    tmp =  matrix->getCoefficient(indexRow, indexCol);
	    if(fabs(tmp) > etol){
		withULVar[i] = 1;
		withULVarSize ++;
		break;
	    }
	}
    }

    int numRows(origNumRows+withULVarSize+1);
    double * rowUb = new double[numRows];
    double * rowLb = new double[numRows];

    CoinFillN(rowLb, numRows, 0.0);
    CoinFillN(rowUb, numRows, 0.0);

    CoinFillN(colLb, numCols, 0.0);
    CoinFillN(colUb, numCols, 0.0);

    /** Set row bounds **/
    for(i = 0; i < origNumRows; i++){
	rowLb[i] = oSolver->getRowLower()[i];
	rowUb[i] = oSolver->getRowUpper()[i];
    }

    rowLb[origNumRows] = -1 * (oSolver->getInfinity());
    rowUb[origNumRows] = optLowerObj * lObjSense;

    /** Set col bounds **/
    for(i = 0; i < numCols; i++){
	colLb[i] = oSolver->getColLower()[i];
	colUb[i] = oSolver->getColUpper()[i];
    }

    OsiSolverInterface * nSolver;

#ifndef COIN_HAS_SYMPHONY
    nSolver = new OsiCbcSolverInterface();
#else
    nSolver = new OsiSymSolverInterface();
#endif

    int * integerVars = new int[numCols];
    double * objCoeffs = new double[numCols];

    CoinFillN(integerVars, numCols, 0);
    CoinFillN(objCoeffs, numCols, 0.0);

    /** Fill in array of integer variables **/
    for(i = 0; i < numCols; i++){
	if(oSolver->isInteger(i)){
	    integerVars[intCnt] = i;
	    intCnt++;
	}
    }

    CoinDisjointCopyN(uObjCoeffs, numCols, objCoeffs);

    CoinPackedMatrix * newMat = new CoinPackedMatrix(false, 0, 0);
    newMat->setDimensions(0, numCols);

    CoinPackedVector row;
    for(i = 0; i < origNumRows; i++){
	for(j = 0; j < numCols; j++){
	    tmp = matrix->getCoefficient(i, j);
	    row.insert(j, tmp);
	}
	newMat->appendRow(row);
	row.clear();
    }

    for(i = 0; i < numCols; i++){
	pos = bS->binarySearch(0, lCols - 1, i, lColIndices);
	if(pos >= 0){
	    tmp = lObjCoeffs[pos] * lObjSense;
	}
	else{
	    tmp = 0.0;
	}
	row.insert(i, tmp);
    }
    newMat->appendRow(row);
    row.clear();

    for(i = 0; i < lRows; i++){
	if(withULVar[i] == 1){
	    cnt++;
	    indexRow = lRowIndices[i];
	    for(j = 0; j < numCols; j++){
		if(varType[j] == MibSVarLinking){
		    tmp =  matrix->getCoefficient(indexRow, j);
		    row.insert(j, tmp);
		    rowLb[origNumRows+cnt] += tmp * lpSol[j];
		    rowUb[origNumRows+cnt] += tmp * lpSol[j];
		}
		else{
		    row.insert(j, 0.0);
		}
	    }
	    newMat->appendRow(row);
	    row.clear();
	}
    }

    nSolver->loadProblem(*newMat, colLb, colUb,
			 objCoeffs, rowLb, rowUb);

    for(i = 0; i < intCnt; i++){
	nSolver->setInteger(integerVars[i]);
    }

    nSolver->setObjSense(uObjSense); //1 min; -1 max

    nSolver->setHintParam(OsiDoReducePrint, true, OsiHintDo);

    delete [] integerVars;
    delete [] withULVar;

    //To Do: sahar: write it more efficient
    OsiSolverInterface *nSolver2 = nSolver;

#ifndef COIN_HAS_SYMPHONY
    dynamic_cast<OsiCbcSolverInterface *>
	(nSolver2)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
    dynamic_cast<OsiSymSolverInterface *>
	(nSolver2)->setSymParam("prep_level", -1);

    dynamic_cast<OsiSymSolverInterface *>
	(nSolver2)->setSymParam("verbosity", -2);

    dynamic_cast<OsiSymSolverInterface *>
	(nSolver)->setSymParam("max_active_nodes", 1);
#endif
    nSolver2->branchAndBound();

    if(nSolver2->isProvenOptimal()){
	const double * newSolution = nSolver2->getColSolution();
	MibSSolution *mibsSol = new MibSSolution(numCols, newSolution,
						 nSolver2->getObjValue(),
						 localModel_);
	
	localModel_->storeSolution(BlisSolutionTypeHeuristic, mibsSol);
    }
}

//#############################################################################
void
MibSCutGenerator::getAlphaTenderIC(const MibSRays &extRay, int numNonBasic,
				   std::vector<double> &alphaVec)
{
    OsiSolverInterface * hSolver = localModel_->solver();
    const CoinPackedMatrix * matrix = hSolver->getMatrixByRow();

    int numCols(hSolver->getNumCols());
    int uCols(localModel_->getUpperDim());
    int lRows(localModel_->getLowerRowNum());
    double etol(localModel_->etol_);
    int * uColIndices = localModel_->getUpperColInd();
    int * lRowIndices = localModel_->getLowerRowInd();
    int * varType = localModel_->getVarType();

    int withULVarSize(0);
    int * withULVar = new int[lRows]();

    int i(0), j(0), k(0);
    int indexRow(0), indexCol(0), mult(0);
    double tmp(0.0), coeff(0.0);

    //Get LL constraints in which UL variables participate
    for(i = 0; i < lRows; i++){
	indexRow = lRowIndices[i];
	for(j = 0; j < uCols; j++){
	    indexCol = uColIndices[j];
	    tmp =  matrix->getCoefficient(indexRow, indexCol);
	    if(fabs(tmp) > etol){
		withULVar[i] = 1;
		withULVarSize ++;
		break;
	    }
	}
    }

    double * ray = new double[numCols];

    for(i = 0; i < numNonBasic; i++){
	alphaVec[i] = -1;
	extRay.toDense(i, ray);
	for(j = 0; j < lRows; j++){
	    if(withULVar[j] == 1){
		indexRow = lRowIndices[j];
		coeff = 0;
		for(k = 0; k < numCols; k++){
		    if(varType[k] == MibSVarLinking){
			tmp =  matrix->getCoefficient(indexRow, k);
			coeff += tmp * ray[k];
		    }
		}
		if(coeff > etol){
		    mult = 1;
		}
		else if(coeff < -1*etol){
		    mult = -1;
		}
		if(fabs(coeff) > etol){
		    tmp = (mult/coeff);
		    if(alphaVec[i] < 0){
			alphaVec[i] = tmp;
		    }
		    else if(alphaVec[i] > tmp){
			alphaVec[i] = tmp;
		    }
		}
	    }
	}
    }

    delete [] ray;
    delete [] withULVar;
}

//############################################################################# 
int
MibSCutGenerator::boundCuts(BcpsConstraintPool &conPool, double *passedObjCoeffs, double &passedRhs,
			    bool &isInfeasible)
{
    /* Derive a bound on the lower level objective function value */
    bool boundCutOptimal
      = localModel_->MibSPar_->entry(MibSParams::boundCutOptimal);

    //parametric or non-parametric
    int boundCutOptimalType =
      localModel_->MibSPar_->entry(MibSParams::boundCutOptimalType);

    std::string feasCheckSolver
	= localModel_->MibSPar_->entry(MibSParams::feasCheckSolver);

    int problemType
	= localModel_->MibSPar_->entry(MibSParams::bilevelProblemType);

    bool allowRemoveCut(localModel_->MibSPar_->entry
			(MibSParams::allowRemoveCut));

    double boundCutTimeLim
	= localModel_->MibSPar_->entry(MibSParams::boundCutTimeLim);

    int boundCutNodeLim
	= localModel_->MibSPar_->entry(MibSParams::boundCutNodeLim);

    MibSTreeNode * node =
      dynamic_cast<MibSTreeNode *>(localModel_->activeNode_);

    if(passedObjCoeffs != NULL){
      boundCutOptimal = true;
      boundCutOptimalType = MibSBoundCutOptimalTypeNonParametric;
    }

    if ((localModel_->boundingPass_ > 1) && (passedObjCoeffs == NULL)){
	return 0;
    }

    /** Set up lp solver **/
    OsiClpSolverInterface lpSolver;
    lpSolver.getModelPtr()->setDualBound(1.0e10);
    lpSolver.messageHandler()->setLogLevel(0);
    double lObjSense = localModel_->getLowerObjSense();
    double * lObjCoeffs = localModel_->getLowerObjCoeffs();
    int lCols(localModel_->getLowerDim());
    int * lColIndices = localModel_->getLowerColInd();
    int uCols(localModel_->getUpperDim());
    int * uColIndices = localModel_->getUpperColInd();
    double * origColLb = localModel_->getOrigColLb();
    double * origColUb = localModel_->getOrigColUb();
    int i(0), index(0);
    double etol(localModel_->etol_);

    OsiSolverInterface * oSolver = localModel_->getSolver();
    double infinity(oSolver->getInfinity());
    bool isTimeLimReached(false);

    CoinPackedMatrix matrix = *oSolver->getMatrixByCol();
    int numCols = localModel_->getLowerDim() + localModel_->getUpperDim();
    int auxCols = oSolver->getNumCols() - numCols;
    int *indDel = new int[auxCols];
    CoinIotaN(indDel, auxCols,numCols);
    matrix.deleteCols(auxCols, indDel);

    int tCols(numCols);
    double * nObjCoeffs = new double[tCols];

    CoinZeroN(nObjCoeffs, tCols);

    if(passedObjCoeffs != NULL){
	memcpy(nObjCoeffs, passedObjCoeffs, sizeof(double) * tCols);
    }
    else{
	for(i = 0; i < lCols; i++){
	    index = lColIndices[i];
	    nObjCoeffs[index] = -lObjSense * lObjCoeffs[i];
	}
    }

    int numCuts(0);
    //double objval = -1 * infinity;
    double lower_objval = -1 * infinity;
    char * colType = new char[tCols];

    if(boundCutOptimal){
      if(((boundCutOptimalType == MibSBoundCutOptimalTypeParametric) &&
	  (node->getIndex() == 0)) ||
	 (boundCutOptimalType == MibSBoundCutOptimalTypeNonParametric) ||
	 (passedObjCoeffs != NULL)){
	/** Create new MibS model to solve bilevel **/
	MibSModel *boundModel = new MibSModel();
	boundModel->setSolver(&lpSolver);
	boundModel->AlpsPar()->setEntry(AlpsParams::msgLevel, -1);
	//boundModel->AlpsPar()->setEntry(AlpsParams::msgLevel, 1000);
	boundModel->AlpsPar()->setEntry(AlpsParams::nodeLimit, boundCutNodeLim);
	boundModel->AlpsPar()->setEntry(AlpsParams::timeLimit, boundCutTimeLim);
	boundModel->BlisPar()->setEntry(BlisParams::heurStrategy, 0);
	boundModel->MibSPar()->setEntry(MibSParams::feasCheckSolver, feasCheckSolver.c_str());
	boundModel->MibSPar()->setEntry(MibSParams::bilevelCutTypes, 0);
	boundModel->MibSPar()->setEntry(MibSParams::printProblemInfo, false);
	boundModel->MibSPar()->setEntry(MibSParams::useBoundCut, false);
	if(passedObjCoeffs != NULL){
	    boundModel->MibSPar()->setEntry(MibSParams::branchStrategy, MibSBranchingStrategyLinking);
	    boundModel->MibSPar()->setEntry(MibSParams::useBendersInterdictionCut, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useGeneralizedNoGoodCut, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useImprovingSolutionIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useImprovingDirectionIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useHypercubeIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useTenderIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useHybridIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useBendersBinaryCut, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::bilevelCutTypes, -1);
	    boundModel->MibSPar()->setEntry(MibSParams::useIntegerNoGoodCut, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useNewPureIntCut, false);
	}
	else{
	  //sahar: these ones should be modified
	    boundModel->MibSPar()->setEntry(MibSParams::branchStrategy, MibSBranchingStrategyLinking);
	    boundModel->MibSPar()->setEntry(MibSParams::useBendersInterdictionCut, PARAM_ON);
	    boundModel->MibSPar()->setEntry(MibSParams::useGeneralizedNoGoodCut, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useImprovingSolutionIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useImprovingDirectionIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useHypercubeIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useTenderIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useHybridIC, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useBendersBinaryCut, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useIntegerNoGoodCut, PARAM_OFF);
	    boundModel->MibSPar()->setEntry(MibSParams::useNewPureIntCut, false);
	    if(boundCutOptimalType == MibSBoundCutOptimalTypeParametric){
	      boundModel->AlpsPar()->setEntry(AlpsParams::deletePrunedNodes, true);
	      boundModel->AlpsPar()->setEntry(AlpsParams::deleteDeadNode, false);
	      boundModel->BlisPar()->setEntry(BlisParams::difference, -2);  
	    }
	}
	    
	double *colUpper = new double[tCols];
	double *colLower = new double[tCols];
	memcpy(colLower, oSolver->getColLower(), sizeof(double) * tCols);
	memcpy(colUpper, oSolver->getColUpper(), sizeof(double) * tCols);
	memcpy(colType, localModel_->colType_, tCols);

	double *lColLbInLProb = new double[lCols];
	double *lColUbInLProb = new double[lCols];
	for(i = 0; i < lCols; i++){
	    index = lColIndices[i];
	    lColLbInLProb[i] = origColLb[index];
	    lColUbInLProb[i] = origColUb[index];
	}

	//interdiction problems
	if(problemType == 1){
	    boundModel->isInterdict_ = true;
	}

	boundModel->loadAuxiliaryData(localModel_->getLowerDim(),
				      localModel_->getLowerRowNum(),
				      localModel_->getLowerColInd(),
				      localModel_->getLowerRowInd(),
				      localModel_->getLowerObjSense(),
				      localModel_->getLowerObjCoeffs(),
				      localModel_->getUpperDim(),
				      localModel_->getUpperRowNum(),
				      localModel_->getUpperColInd(),
				      localModel_->getUpperRowInd(),
				      localModel_->structRowNum_,
				      localModel_->structRowInd_,
				      0, NULL, lColLbInLProb, lColUbInLProb);

	boundModel->loadProblemData(matrix, colLower, colUpper, nObjCoeffs,
				    oSolver->getRowLower(), oSolver->getRowUpper(),
				    colType, 1.0, oSolver->getInfinity(),
				    oSolver->getRowSense());

	int argc = 1;
	char** argv = new char* [1];
	argv[0] = const_cast<char *>("mibs");

#ifdef  COIN_HAS_MPI
	AlpsKnowledgeBrokerMPI broker(argc, argv, *boundModel);
#else
	AlpsKnowledgeBrokerSerial broker(argc, argv, *boundModel);
#endif

	broker.search(boundModel);

	//if (boundModel->getNumSolutions() > 0){
	//    double *solution = boundModel->incumbent();
	//}

	broker.printBestSolution();
	if(broker.getSolStatus() == AlpsExitStatusInfeasible){
	    isInfeasible = true;
	}
	else{
	    if(broker.getBestNode()){
		lower_objval = broker.getBestNode()->getQuality();
	    }
	    else{
		if(boundModel->getNumSolutions() > 0){
		    lower_objval = boundModel->getKnowledgeBroker()->getBestQuality();
		}
		else{
		    lower_objval = -1 * infinity;
		}
	    }
	}

	if(boundCutOptimalType == MibSBoundCutOptimalTypeParametric){
	  AlpsSubTree *boundProbTree = broker.getWorkingSubTree();
	  localModel_->setBoundProbRoot(boundProbTree->getRoot());
	  localModel_->setBoundProbLinkingPool(boundModel->seenLinkingSolutions);
	  int numStoredCuts(0);
	  findLeafNodes(localModel_->getBoundProbRoot(), &numStoredCuts,
			&localModel_->boundProbLeafNum_,
			localModel_->boundProbCutPoolStarts_,
			localModel_->boundProbCutPoolIndices_,
			localModel_->boundProbCutPoolValues_,
			localModel_->boundProbCutPoolBounds_,
			localModel_->boundProbCutPoolSource_,
			localModel_->boundProbLeafNodeCutInf_,
			localModel_->boundProbLeafNodeCutStarts_,
			localModel_->boundProbLeafLb_,
			localModel_->boundProbLeafUb_);

	  if(isTimeLimReached == true){
	    goto TERM_BOUNDCUT;
	  }
	}
	
	delete [] colLower;
        delete [] colUpper;
	delete [] lColLbInLProb;
	delete [] lColUbInLProb;
	delete boundModel;
      }
    }else if (localModel_->getNumSolutions() > 0){
	memcpy(colType, localModel_->colType_, tCols);
	for (i = 0; i < uCols; i++){
	    colType[uColIndices[i]] = 'C';
	}

	//Create new upperbound for lower level variables (to fix them)
	BlisSolution* blisSol = dynamic_cast<BlisSolution*>(
	   localModel_->getKnowledgeBroker()->getBestKnowledge(
			       AlpsKnowledgeTypeSolution).first);
	   const double * sol;
	   sol = blisSol->getValues();
	   int lN(localModel_->getLowerDim());
	   int * lowerColInd = localModel_->getLowerColInd();
	   int LowZero(0);
	   std::vector<int> zeroList;

	   for (i=0; i<lN; i++){
	       if ((sol[lowerColInd[i]]>-etol)&&(sol[lowerColInd[i]]<etol)){
		   zeroList.push_back(lowerColInd[i]);
		   LowZero ++;
	       }
	   }
	   double *NewColUpper = new double[numCols];
	   memcpy(NewColUpper, oSolver->getColUpper(), sizeof(double) * numCols);
	   for(i=0; i<LowZero/2; i++){
	       index = zeroList[i];
	       NewColUpper[index] = 0;
	   }
	   /** Create new MibS model to solve bilevel(with new upperbound) **/
	   MibSModel NewboundModel;
	   NewboundModel.setSolver(&lpSolver);
	   NewboundModel.AlpsPar()->setEntry(AlpsParams::msgLevel, -1);

	   NewboundModel.loadAuxiliaryData(localModel_->getLowerDim(),
					   localModel_->getLowerRowNum(),
					   localModel_->getLowerColInd(),
					   localModel_->getLowerRowInd(),
					   localModel_->getLowerObjSense(),
					   localModel_->getLowerObjCoeffs(),
					   localModel_->getUpperDim(),
					   localModel_->getUpperRowNum(),
					   localModel_->getUpperColInd(),
					   localModel_->getUpperRowInd(),
					   localModel_->structRowNum_,
					   localModel_->structRowInd_,
					   0, NULL, NULL, NULL);
	   NewboundModel.loadProblemData(matrix,
					 oSolver->getColLower(), NewColUpper,
					 nObjCoeffs,
					 oSolver->getRowLower(),
					 oSolver->getRowUpper(),
					 localModel_->colType_, 1.0,
					 oSolver->getInfinity(), oSolver->getRowSense());

	   int argc1 = 1;
	   char** argv1 = new char* [1];
	   argv1[0] = const_cast<char *>("mibs");

#ifdef  COIN_HAS_MPI
	   AlpsKnowledgeBrokerMPI Newbroker(argc1, argv1, NewboundModel);
#else
	   AlpsKnowledgeBrokerSerial Newbroker(argc1, argv1, NewboundModel);
#endif

	   NewboundModel.MibSPar()->setEntry(MibSParams::bilevelCutTypes, 1);
	   NewboundModel.MibSPar()->setEntry(MibSParams::useBendersInterdictionCut, PARAM_ON);

	   NewboundModel.MibSPar()->setEntry(MibSParams::useLowerObjHeuristic, false);
	   NewboundModel.MibSPar()->setEntry(MibSParams::useObjCutHeuristic, false);
	   NewboundModel.MibSPar()->setEntry(MibSParams::useWSHeuristic, false);
	   NewboundModel.MibSPar()->setEntry(MibSParams::useGreedyHeuristic, false);

	   Newbroker.search(&NewboundModel);

	   Newbroker.printBestSolution();
	   if (NewboundModel.getNumSolutions() > 0){
               //objval = NewboundModel.getKnowledgeBroker()->getBestQuality();
#if 0
	       double objval1(boundModel.getKnowledgeBroker()->getBestQuality());
	       std::cout<<"obj="<<objval1<<std::endl;
	       std::cout<<"objWithRest="<<objval<<std::endl;
#endif
	   }
	   zeroList.clear();
    }

    if((boundCutOptimalType == MibSBoundCutOptimalTypeParametric) &&
       (node->getIndex() > 0)){
      double cutLb(0.0);
      cutLb = getRhsParamBoundCut(&isTimeLimReached);
      if(isTimeLimReached == true){
	goto TERM_BOUNDCUT;
      }
      if(cutLb + etol >= infinity){
	isInfeasible = true;
      }
      lower_objval = cutLb;
    }

    if(passedObjCoeffs != NULL){
	passedRhs = -1 * lower_objval;
    }
    else if(isInfeasible == true){
	localModel_->bS_->shouldPrune_ = true;
    }
    else{
	if (lower_objval > -1 * infinity){
	    double cutub(infinity);
	    std::vector<int> indexList;
	    std::vector<double> valsList;
	    for(i = 0; i < lCols; i++){
		if (lObjCoeffs[i] == 0.0){
		    continue;
		}
		index = lColIndices[i];
		indexList.push_back(index);
		valsList.push_back(-lObjSense *lObjCoeffs[i]);
	    }
	    numCuts += addCut(conPool, lower_objval, cutub, indexList, valsList,
			      allowRemoveCut);
	    indexList.clear();
	    valsList.clear();
	}
    }

 TERM_BOUNDCUT:
    delete[] indDel;
    delete [] colType;
    delete [] nObjCoeffs;

    return numCuts;
}

//############################################################################# 
void
MibSCutGenerator::findLeafNodes(AlpsTreeNode *node, int *numStoredCuts,
				int *numLeafNodes,
				std::vector<int> &cutStarts,
				std::vector<int> &cutIndices,
				std::vector<double> &cutValues,
				std::vector<double> &cutBounds,
				std::vector<int> &sourceNode,
				std::vector<int> &leafNodeCutInf,
				std::vector<int> &leafNodeCutStatrs,
				std::vector<double> &leafNodeLBs,
				std::vector<double> &leafNodeUBs)
{

  assert(node);

  int i(0), j(0), k(0);
  int numChildren = node->getNumChildren();


  if(node->getIndex() == 0){
    cutStarts.push_back(0);
    leafNodeCutStatrs.push_back(0);
  }

  if(numChildren == 0){
    *numLeafNodes = *numLeafNodes + 1;
    int numModify(0), index(0), nodeIndex(0), tmpInt(0);
    int numAllGenCut(0), pos(0), tmpStart(0), constSize(0);
    int tmpNumCuts(0);   
    double value(0.0);
    int numCoreVars(localModel_->getUpperDim() +
		    localModel_->getLowerDim());
    BlisNodeDesc* pathDesc = NULL;
    BlisConstraint *aCon = NULL;
    MibSTreeNode *tmpMibsNode = NULL;
    std::vector<AlpsTreeNode *> leafToRootPath;
    double *startColLB = new double[numCoreVars];
    double *startColUB = new double[numCoreVars];
    CoinFillN(startColLB, numCoreVars, -ALPS_DBL_MAX);
    CoinFillN(startColUB, numCoreVars, ALPS_DBL_MAX);
    AlpsTreeNode *parent = node->getParent();
    leafToRootPath.push_back(node);
    //note: in bounding problem the only explicit node is the root node.
    while(parent){
      leafToRootPath.push_back(parent);
      if(parent->getIndex() > 0){
	parent = parent->getParent();
      }
      else{
	break;
      }
    }
    for(i = static_cast<int> (leafToRootPath.size() - 1); i > -1; --i){
      pathDesc = dynamic_cast<BlisNodeDesc*>((leafToRootPath.at(i))->getDesc());

      numModify = pathDesc->getVars()->lbHard.numModify;
      for(k = 0; k < numModify; ++k){
	index = pathDesc->getVars()->lbHard.posModify[k];
	value = pathDesc->getVars()->lbHard.entries[k];
	startColLB[index] = CoinMax(startColLB[index], value);
      }
      
      numModify = pathDesc->getVars()->ubHard.numModify;
      for(k = 0; k < numModify; ++k){
	index = pathDesc->getVars()->ubHard.posModify[k];
	value = pathDesc->getVars()->ubHard.entries[k];
	startColUB[index] = CoinMin(startColUB[index], value);
      }
      
      numModify = pathDesc->getVars()->lbSoft.numModify;
      for(k = 0; k < numModify; ++k){
	index = pathDesc->getVars()->lbSoft.posModify[k];
	value = pathDesc->getVars()->lbSoft.entries[k];
	startColLB[index] = CoinMax(startColLB[index], value);
      }
      
      numModify = pathDesc->getVars()->ubSoft.numModify;
      for(k = 0; k < numModify; ++k){
	index = pathDesc->getVars()->ubSoft.posModify[k];
	value = pathDesc->getVars()->ubSoft.entries[k];
	startColUB[index] = CoinMin(startColUB[index], value);
      }

      tmpInt = pathDesc->getCons()->numAdd;
      tmpMibsNode = dynamic_cast<MibSTreeNode*>(leafToRootPath.at(i));
      nodeIndex = tmpMibsNode->getIndex();
      if(tmpMibsNode->getIsCutStored() == true){ 
	if(tmpInt > 0){
           numAllGenCut = (int) sourceNode.size();
	  for(k = 0; k < numAllGenCut; k++){
	    if(sourceNode[k] == nodeIndex){
	      pos = k;
	      break;
	    }
	  }
	  for(k = pos; k < pos + tmpInt; k++){
	    leafNodeCutInf.push_back(k);
	    tmpNumCuts ++;
	  }
	}
      }
      else{
	tmpMibsNode->setIsCutStored(true);
	for(k = 0; k < tmpInt; ++k){
	  leafNodeCutInf.push_back(*numStoredCuts);
	  tmpNumCuts ++;    
	  *numStoredCuts = *numStoredCuts + 1;
	  aCon = dynamic_cast<BlisConstraint *>
	    (pathDesc->getCons()->objects[k]);
	  cutBounds.push_back(aCon->getLbSoft());
	  cutBounds.push_back(aCon->getUbSoft());
	  constSize = aCon->getSize();
	  cutIndices.insert(cutIndices.end(), aCon->getIndices(),
			    aCon->getIndices() + constSize);
	  cutValues.insert(cutValues.end(), aCon->getValues(),
			   aCon->getValues() + constSize);
	  tmpStart = cutStarts.at(cutStarts.size() - 1);
	  cutStarts.push_back(tmpStart + constSize);
	  sourceNode.push_back(nodeIndex);
	}
      }
    }
    tmpStart = leafNodeCutStatrs.at(leafNodeCutStatrs.size() - 1);
    leafNodeCutStatrs.push_back(tmpStart + tmpNumCuts);
    leafNodeLBs.insert(leafNodeLBs.end(), startColLB,
		       startColLB + numCoreVars);
    leafNodeUBs.insert(leafNodeUBs.end(), startColUB,
		       startColUB + numCoreVars);

    leafToRootPath.clear();
    delete [] startColLB;
    delete [] startColUB;
  }
  else{
    for(j = 0; j < numChildren; j++){
      findLeafNodes(node->getChild(j), numStoredCuts, numLeafNodes,
		    cutStarts, cutIndices, cutValues, cutBounds, sourceNode,
		    leafNodeCutInf, leafNodeCutStatrs, leafNodeLBs, leafNodeUBs);
    }
  }
}

//#############################################################################
double
MibSCutGenerator::getRhsParamBoundCut(bool *isTimeLimReached)
{
  int i(0);
  double etol(localModel_->etol_);
  double cutLb(localModel_->getSolver()->getInfinity());
  int leafNum(localModel_->boundProbLeafNum_);
  double leafNodeLB(0.0);

  for(i = 0; i < leafNum; i++){
    leafNodeLB = solveLeafNode(i, isTimeLimReached);
    if(leafNodeLB < cutLb - etol){
      cutLb = leafNodeLB;
    } 
  }

  return cutLb;
} 
//#############################################################################
double
MibSCutGenerator::solveLeafNode(int leafNodeIndex, bool *isTimeLimReached)
{

  std::string feasCheckSolver =
    localModel_->MibSPar_->entry(MibSParams::feasCheckSolver);
  
  OsiSolverInterface * hSolver = localModel_->getSolver();

  int i;
  int index(0);
  double bound(0.0), value(0.0), lowerObjValue(0.0);
  double etol(localModel_->etol_);
  double infinity(hSolver->getInfinity());
  int uCols(localModel_->getUpperDim());
  int lCols(localModel_->getLowerDim());
  int numCols(uCols + lCols);
  int numOrigRows(localModel_->getNumOrigCons());
  double *origRowLb(localModel_->getOrigRowLb());
  double *origRowUb(localModel_->getOrigRowUb());

  int numRows(0);
  double lObjSense(localModel_->getLowerObjSense());

  bool isLinkFixed(true);
  //bool isBoundChanged(false);
  std::vector<double> linkSol;

  double *lObjCoeffs = localModel_->getLowerObjCoeffs();
  int *uColInd = localModel_->getUpperColInd();
  int *lColInd = localModel_->getLowerColInd();
  int *varType = localModel_->getVarType();

  double *leafColLb = new double[numCols];
  double *leafColUb = new double[numCols];
  CoinZeroN(leafColLb, numCols);
  CoinZeroN(leafColUb, numCols);
  std::copy(localModel_->boundProbLeafLb_.begin() + leafNodeIndex * numCols,
	    localModel_->boundProbLeafLb_.begin() + (leafNodeIndex + 1) * numCols,
	    leafColLb);

  std::copy(localModel_->boundProbLeafUb_.begin() + leafNodeIndex * numCols,
	    localModel_->boundProbLeafUb_.begin() + (leafNodeIndex + 1) * numCols,
	    leafColUb);
  
  const double *colLb = hSolver->getColLower();
  const double *colUb = hSolver->getColUpper();

  double *newColLb = new double[numCols];
  double *newColUb = new double[numCols];
  //CoinZeroN(newColLb, numCols);
  //CoinZeroN(newColUb, numCols);
  //CoinCopyN(leafColLb, numCols, newColLb);
  //CoinCopyN(leafColUb, numCols, newColUb);
  memcpy(newColLb, leafColLb, sizeof(double) * numCols);
  memcpy(newColUb, leafColUb, sizeof(double) * numCols);

  double *upperSol = new double[numCols];
  //CoinZeroN(upperSol, uCols);

  /*std::map<std::vector<double>, LINKING_SOLUTION> linkingPool
    = localModel_->getBoundProbLinkingPool();*/

  for(i = 0; i < numCols; i++){
    if(colLb[i] - leafColLb[i] > etol){
      newColLb[i] = colLb[i];
      //isBoundChanged = true;
    }
    if(leafColUb[i] - colUb[i] > etol){
      newColUb[i] = colUb[i];
      //isBoundChanged = true;
    }
    if(newColLb[i] - newColUb[i] > etol){
      bound = infinity;
      goto TERM_SOLVELEAFNODE;
    }
  }

  memcpy(upperSol, newColLb, sizeof(double) * numCols);
  for(i = 0; i < uCols; i++){
      index = uColInd[i];
      if(varType[index] == MibSVarLinking){
	  if(fabs(newColLb[index] - newColUb[index]) <= etol){
	      value = floor(newColLb[index] + 0.5);
	      linkSol.push_back(floor(value));
	      upperSol[i] = value;
	  }
	  else{
	      isLinkFixed = false;
	      break;
	  }
      }
  }

  if(isLinkFixed == true){
    //should solve UB with new bounds
    //first, if the bounds are not changed, we check the linking
    //pool of bounding problem to see if the corresponding UB problem
    //is solved or not.
    //If not, we check to see if there is linkSol in the linking pool
    //of either bounding problem or main problem. If so, we can get
    //the optimal objective of second-level problem from the pool.
    /*if(linkingPool.find(linkSol) != linkingPool.end()){
      if(linkingPool[linkSol].tag == MibSLinkingPoolTagUBIsSolved){
	if(linkingPool[linkSol].UBSolution.size() <= 1){
	  bound = infinity;
	  goto TERM_SOLVELEAFNODE; 
	}
	else{
	  if(isBoundChanged == false){
	    bound = linkingPool[linkSol].UBObjValue;
	    goto TERM_SOLVELEAFNODE; 
	  }
	  //lowerObjValue = linkingPool[linkSol].lowerObjValue;
	}
      }  
      else if(linkingPool[linkSol].tag == MibSLinkingPoolTagLowerIsFeasible){
	lowerObjValue = linkingPool[linkSol].lowerObjValue;
      }
      else{
	bound = infinity;
	goto TERM_SOLVELEAFNODE;
      }
    }
    else if(localModel_->seenLinkingSolutions.find(linkSol) !=
	    localModel_->seenLinkingSolutions.end()){
      if(localModel_->seenLinkingSolutions[linkSol].tag ==
	 MibSLinkingPoolTagUBIsSolved){
	if(linkingPool[linkSol].UBSolution.size() <= 1){
	  bound = infinity;
	  goto TERM_SOLVELEAFNODE;
	}
	else{
	  lowerObjValue = localModel_->seenLinkingSolutions[linkSol].lowerObjValue;
	}
      }
      else if(localModel_->seenLinkingSolutions[linkSol].tag ==
	      MibSLinkingPoolTagLowerIsFeasible){
	lowerObjValue = localModel_->seenLinkingSolutions[linkSol].lowerObjValue;
      }
      else{
	bound = infinity;
	goto TERM_SOLVELEAFNODE;
      }
    }
    else{*/
      //we should solve second-level problem
      //sahar: we can add the result of solving second-level problem to
      //the linking pool of main problem to use it later, but the current
      //format of addSolutionToSeenLinkingSolutionPool does not allow it.
      //the current implementation does not get the linkSol as an argument.
      //change the format later.
      MibSBilevel *bS = localModel_->getMibSBilevel();
      if(bS->lSolver_){
	bS->lSolver_ = bS->setUpModel(hSolver, false, upperSol);
      }
      else{
	bS->lSolver_ = bS->setUpModel(hSolver, true, upperSol);
      }
      OsiSolverInterface *lSolver = bS->lSolver_;
      solveMips(lSolver);

      if((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
					     (dynamic_cast<OsiSymSolverInterface *>
					      (lSolver)->getSymphonyEnvironment()))){
	*isTimeLimReached = true;
	goto TERM_SOLVELEAFNODE;
      }

      if(lSolver->isProvenOptimal()){
	lowerObjValue = lSolver->getObjValue() * lObjSense;
	
      }
      else{
	bound = infinity;
	goto TERM_SOLVELEAFNODE;
      }
      //}
    //setting up UB
    CoinPackedMatrix *newMatrix = new CoinPackedMatrix(false, 0, 0);
    newMatrix->setDimensions(0, numCols);
    numRows = numOrigRows;
    CoinPackedMatrix origMatrix = *localModel_->origConstCoefMatrix_;
    origMatrix.reverseOrdering();
    for(i = 0; i < numOrigRows; i++){
	newMatrix->appendRow(origMatrix.getVector(i));
    }
    
    int numRowsUB(numRows + 1);
    double *rowLbUB = new double[numRowsUB];
    double *rowUbUB = new double[numRowsUB];
    CoinDisjointCopyN(origRowLb, numRows, rowLbUB);
    CoinDisjointCopyN(origRowUb, numRows, rowUbUB);
    
    OsiSolverInterface *UBSolver;
    if (feasCheckSolver == "Cbc"){
      UBSolver = new OsiCbcSolverInterface();
    }else if (feasCheckSolver == "SYMPHONY"){
#ifdef COIN_HAS_SYMPHONY
      UBSolver = new OsiSymSolverInterface();
#else
      throw CoinError("SYMPHONY chosen as solver, but it has not been enabled",
		      "solveLeafNode", "MibSCutGenerator");
#endif
    }else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
      UBSolver = new OsiCpxSolverInterface();
#else
      throw CoinError("CPLEX chosen as solver, but it has not been enabled",
		      "solveLeafNode", "MibSCutGenerator");
#endif
    }else{
      throw CoinError("Unknown solver chosen",
		      "solveLeafNode", "MibSCutGenerator");
    }
    
    CoinPackedVector row;
    double *objCoeffs = new double[numCols];
    CoinZeroN(objCoeffs, numCols);
    for(i = 0; i < lCols; i++){
      value = lObjCoeffs[i] * lObjSense;
      row.insert(lColInd[i], value);
      objCoeffs[lColInd[i]] = -1 * value;
    }

    newMatrix->appendRow(row);

    row.clear();
    
    rowLbUB[numRows] = -1 * infinity;
    rowUbUB[numRows] = lowerObjValue;

    UBSolver->loadProblem(*newMatrix, newColLb, newColUb,
			  objCoeffs, rowLbUB, rowUbUB);

    for(i = 0; i < numCols; i++){
      if(hSolver->isInteger(i)){
	UBSolver->setInteger(i);
      }
    }

    UBSolver->setObjSense(1);

    UBSolver->setHintParam(OsiDoReducePrint, true, OsiHintDo);

    solveMips(UBSolver);

    if((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
					   (dynamic_cast<OsiSymSolverInterface *>
					    (UBSolver)->getSymphonyEnvironment()))){
      *isTimeLimReached = true;
    }

    if(UBSolver->isProvenOptimal()){
      bound = UBSolver->getObjValue() * UBSolver->getObjSense();

    }
    else{
      bound = infinity;
    }

    delete [] rowLbUB;
    delete [] rowUbUB;
    delete [] objCoeffs;
    delete newMatrix;
    delete UBSolver;
  }
  else{
    std::vector<double> rowLbVec;
    std::vector<double> rowUbVec;
    CoinPackedMatrix *newMatrix = getLeafConst(leafNodeIndex, numRows, rowLbVec, rowUbVec);
    double *rowLb = new double[numRows];
    double *rowUb = new double[numRows];
    CoinDisjointCopyN(origRowLb, numOrigRows, rowLb);
    CoinDisjointCopyN(origRowUb, numOrigRows, rowUb);
    std::copy(rowLbVec.begin(), rowLbVec.end(), rowLb + numOrigRows);
    std::copy(rowUbVec.begin(), rowUbVec.end(), rowUb + numOrigRows);
    double *objCoeffs = new double[numCols];
    CoinZeroN(objCoeffs, numCols);
    for(i = 0; i < lCols; i++){
      value = lObjCoeffs[i] * lObjSense;
      objCoeffs[lColInd[i]] = -1 * value;
    }
    
    //based on value of relaxTypeParamBoundCut, we solve
    //problem S or P of leaf node with new bounds
    int relaxType(localModel_->MibSPar_->entry
		  (MibSParams::relaxTypeParamBoundCut));
    
    if(relaxType == MibSRelaxTypeParamBoundCutMIP){

      OsiSolverInterface *relaxSolver;
      if (feasCheckSolver == "Cbc"){
	relaxSolver = new OsiCbcSolverInterface();
      }else if (feasCheckSolver == "SYMPHONY"){
#ifdef COIN_HAS_SYMPHONY
	relaxSolver = new OsiSymSolverInterface();
#else
	throw CoinError("SYMPHONY chosen as solver, but it has not been enabled",
			"solveLeafNode", "MibSCutGenerator");
#endif
      }else if (feasCheckSolver == "CPLEX"){
	#ifdef COIN_HAS_CPLEX
	relaxSolver = new OsiCpxSolverInterface();
#else
	throw CoinError("CPLEX chosen as solver, but it has not been enabled",
			"solveLeafNode", "MibSCutGenerator");
#endif
      }else{
	throw CoinError("Unknown solver chosen",
			"solveLeafNode", "MibSCutGenerator");
      }

      relaxSolver->loadProblem(*newMatrix, newColLb, newColUb,
			       objCoeffs, rowLb, rowUb);

      for(i = 0; i < numCols; i++){
	if(hSolver->isInteger(i)){
	  relaxSolver->setInteger(i);
	}
      }

      relaxSolver->setObjSense(1);

      relaxSolver->setHintParam(OsiDoReducePrint, true, OsiHintDo);

      solveMips(relaxSolver);

      if((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
					     (dynamic_cast<OsiSymSolverInterface *>
					      (relaxSolver)->getSymphonyEnvironment()))){
	*isTimeLimReached = true;
      }
      
      if(relaxSolver->isProvenOptimal()){
	bound = relaxSolver->getObjValue() * relaxSolver->getObjSense();
      }
      else{
	bound = infinity;
      }

      delete relaxSolver;
    }
    else if(relaxType == MibSRelaxTypeParamBoundCutLP){
      double timeLimit(localModel_->AlpsPar()->entry(AlpsParams::timeLimit));

      double remainingTime(0.0);

      remainingTime = timeLimit - localModel_->broker_->subTreeTimer().getTime();

      //sahar:Fix this by setting the time limit for relax solver
      if(remainingTime < etol){
	*isTimeLimReached = true; 
	goto TERM_SOLVELEAFNODE;
      }
      
      OsiSolverInterface *relaxSolver = new OsiClpSolverInterface();
      relaxSolver->loadProblem(*newMatrix, newColLb, newColUb,
			       objCoeffs, rowLb, rowUb);

      relaxSolver->setObjSense(1);

      relaxSolver->messageHandler()->setLogLevel(0);

      relaxSolver->initialSolve();

      remainingTime = timeLimit - localModel_->broker_->subTreeTimer().getTime();

      //sahar:Fix this by setting the time limit for relax solver
      if(remainingTime < etol){
	*isTimeLimReached = true;
      }
      else{
	if(relaxSolver->isProvenOptimal()){
	  bound = relaxSolver->getObjValue() * relaxSolver->getObjSense();
	}
	else{
	  bound = infinity;
	}
      }
      delete relaxSolver;
    }
    delete newMatrix;
    delete [] rowLb;
    delete [] rowUb;
    delete [] objCoeffs;
  }

 TERM_SOLVELEAFNODE:
  delete [] leafColLb;
  delete [] leafColUb;
  delete [] newColLb;
  delete [] newColUb;
  delete [] upperSol;
  linkSol.clear();

  return bound;
}

//#############################################################################
CoinPackedMatrix*
MibSCutGenerator::getLeafConst(int nodeIndex,int &numRows, std::vector<double> &rowLb,
			       std::vector<double> &rowUb)
{
  
  int i(0), j(0);
  int rowIndex(0), rowStart(0), rowEnd(0);
  int numCols(localModel_->getUpperDim() + localModel_->getLowerDim());
  int numOrigRows(localModel_->getNumOrigCons());
  int start(localModel_->boundProbLeafNodeCutStarts_[nodeIndex]);
  int numAddedRows(localModel_->boundProbLeafNodeCutStarts_[nodeIndex + 1] - start);
  CoinPackedMatrix origMatrix = *localModel_->origConstCoefMatrix_;
  origMatrix.reverseOrdering(); 

  CoinPackedMatrix *leafConst = new CoinPackedMatrix(false, 0, 0);
  leafConst->setDimensions(0, numCols);
  
  CoinPackedVector row;

  numRows = numOrigRows + numAddedRows;
  for(i = 0; i < numOrigRows; i++){
    leafConst->appendRow(origMatrix.getVector(i));  
  }
  
  for(i = start; i < start + numAddedRows; i++){
    rowIndex = localModel_->boundProbLeafNodeCutInf_[i];
    rowStart = localModel_->boundProbCutPoolStarts_[rowIndex];
    rowEnd = localModel_->boundProbCutPoolStarts_[rowIndex + 1];
    for(j = rowStart; j < rowEnd; j++){
      row.insert(localModel_->boundProbCutPoolIndices_[j], localModel_->boundProbCutPoolValues_[j]);
    }
    leafConst->appendRow(row);
    row.clear();
    rowLb.push_back(localModel_->boundProbCutPoolBounds_[2 * rowIndex]);
    rowUb.push_back(localModel_->boundProbCutPoolBounds_[2 * rowIndex + 1]);   
  }

  return leafConst;

}

//#############################################################################
void
MibSCutGenerator::solveMips(OsiSolverInterface * mipSolver)
{

  std::string feasCheckSolver =
    localModel_->MibSPar_->entry(MibSParams::feasCheckSolver);

  int maxThreadsLL(localModel_->MibSPar_->entry
		   (MibSParams::maxThreadsLL));

  int whichCutsLL(localModel_->MibSPar_->entry
		  (MibSParams::whichCutsLL));

  double timeLimit(localModel_->AlpsPar()->entry(AlpsParams::timeLimit));

  double remainingTime(0.0);

  remainingTime = timeLimit - localModel_->broker_->subTreeTimer().getTime();
  remainingTime = CoinMax(remainingTime, 0.00);

  if (feasCheckSolver == "Cbc"){
        dynamic_cast<OsiCbcSolverInterface *>
	  (mipSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
  }else if (feasCheckSolver == "SYMPHONY"){
#if COIN_HAS_SYMPHONY
        sym_environment *env = dynamic_cast<OsiSymSolverInterface *>
	  (mipSolver)->getSymphonyEnvironment();
        sym_set_int_param(env, "use_hot_starts", FALSE);
	sym_set_dbl_param(env, "time_limit", remainingTime);
	sym_set_int_param(env, "do_primal_heuristic", FALSE);
	sym_set_int_param(env, "verbosity", -2);
	sym_set_int_param(env, "prep_level", -1);
	sym_set_int_param(env, "max_active_nodes", maxThreadsLL);
	sym_set_int_param(env, "tighten_root_bounds", FALSE);
	sym_set_int_param(env, "max_sp_size", 100);
	sym_set_int_param(env, "do_reduced_cost_fixing", FALSE);
	if (whichCutsLL == 0){
	  sym_set_int_param(env, "generate_cgl_cuts", FALSE);
	}else{
	  sym_set_int_param(env, "generate_cgl_gomory_cuts", GENERATE_DEFAULT);
	}
	if (whichCutsLL == 1){
	  sym_set_int_param(env, "generate_cgl_knapsack_cuts",
			    DO_NOT_GENERATE);
	  sym_set_int_param(env, "generate_cgl_probing_cuts",
			    DO_NOT_GENERATE);
	  sym_set_int_param(env, "generate_cgl_clique_cuts",
			    DO_NOT_GENERATE);
	  sym_set_int_param(env, "generate_cgl_twomir_cuts",
			    DO_NOT_GENERATE);
	  sym_set_int_param(env, "generate_cgl_flowcover_cuts",
			    DO_NOT_GENERATE);
	}
#endif
  }else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
    mipSolver->setHintParam(OsiDoReducePrint);
    mipSolver->messageHandler()->setLogLevel(0);
        CPXENVptr cpxEnv =
	  dynamic_cast<OsiCpxSolverInterface*>(mipSolver)->getEnvironmentPtr();
	assert(cpxEnv);
	CPXsetintparam(cpxEnv, CPX_PARAM_SCRIND, CPX_OFF);
	CPXsetintparam(cpxEnv, CPX_PARAM_THREADS, maxThreadsLL);
#endif
  }

  mipSolver->branchAndBound();
}
  
//#############################################################################
int
MibSCutGenerator::generalizedNoGoodCut(BcpsConstraintPool &conPool)
{

    int useLinkingSolutionPool(localModel_->MibSPar_->entry
		   (MibSParams::useLinkingSolutionPool));

    bool allowRemoveCut(localModel_->MibSPar_->entry
			(MibSParams::allowRemoveCut));
    
    OsiSolverInterface * solver = localModel_->solver();

    bool isTimeLimReached(false);
    int numCuts(0);
    double etol(localModel_->etol_);
    const double * sol = solver->getColSolution();
    int uN(localModel_->upperDim_);
    int * upperColInd = localModel_->getUpperColInd();
    int * varType = localModel_->getVarType();

    int i(0), index(0);
    double cutub(- 1.0);
    double cutlb(- solver->getInfinity());
    std::vector<int> indexList;
    std::vector<double> valsList;

    MibSBilevel *bS = localModel_->bS_;

    bool shouldFindBestSol(true);

    if ((useLinkingSolutionPool == PARAM_ON &&
         bS->tagInSeenLinkingPool_ == MibSLinkingPoolTagIsNotSet) ||
        (useLinkingSolutionPool != PARAM_ON && bS->isLowerSolved_ == false)){
       goto TERM_GENERALNOGOOD;
    }
    
    if(((useLinkingSolutionPool != PARAM_ON) && ((bS->isUBSolved_ == true) ||
				     ((bS->isLowerSolved_ == true) &&
				      (bS->isProvenOptimal_ == false)))) ||
       ((useLinkingSolutionPool == PARAM_ON) &&
	((bS->tagInSeenLinkingPool_ == MibSLinkingPoolTagLowerIsInfeasible) ||
				     (bS->tagInSeenLinkingPool_ ==
				      MibSLinkingPoolTagUBIsSolved)))){
	shouldFindBestSol = false;
    }

    
    if(shouldFindBestSol == true){
	storeBestSolHypercubeIC(sol, bS->objVal_, isTimeLimReached);
    }

    if(isTimeLimReached == true){
	goto TERM_GENERALNOGOOD;
    }	

    for(i = 0; i < uN; i++){
	index = upperColInd[i];
	if(varType[index] == MibSVarLinking){
	    indexList.push_back(index);
	    if(sol[index] > etol){
		valsList.push_back(1.0);
		cutub += 1.0;
	    }
	    else{
		valsList.push_back(- 1.0);
	    }
	}
    }

    assert(indexList.size() == valsList.size());

    numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, allowRemoveCut);

 TERM_GENERALNOGOOD:

    return numCuts;

}
    
//########################################################################### 
double *
MibSCutGenerator::findDeepestLandPCut_ValFunc()
{

  // VERIFY THAT THIS WORKS WITH > 1 UL CONSTRAINT

  /* Construct the CGLP to find the deepest Lift and Project Cut */

  OsiSolverInterface * cglpSolver = new OsiClpSolverInterface();
  //OsiSolverInterface * cglpSolver = new OsiSymSolverInterface();
  OsiSolverInterface * oSolver = localModel_->solver();

  int numOrigRows = localModel_->numOrigCons_;
  int numLowerRows = localModel_->lowerRowNum_;
  int numUpperRows = numOrigRows - numLowerRows;
  const int numCols = oSolver->getNumCols();
  const int numRows = oSolver->getNumRows();
  const CoinPackedMatrix * matrix = oSolver->getMatrixByCol();
  const double * rightHandSide = oSolver->getRightHandSide();
  MibSBilevel *bS = localModel_->bS_;
  int * upperColInd = localModel_->getUpperColInd();
  int * lowerColInd = localModel_->getLowerColInd();
  int * lowerRowInd = localModel_->getLowerRowInd();
  double * lowerObjCoeffs = localModel_->getLowerObjCoeffs();

  int numEntries(numCols + 1);
  double * cutVals = new double[numEntries];
  CoinZeroN(cutVals, numEntries);

  int numULCols = localModel_->getUpperDim();
  int numLLCols = localModel_->getLowerDim();
  double * upperSol = bS->upperSolutionOrd_; // UL portion from LR soln
  double * lowerSol = bS->lowerSolutionOrd_; // LL portion from LR soln
  double * optLowerSol = bS->optLowerSolutionOrd_; // optimal LL solution 

  /* the negative and positive slopes of the LL value function */
  double leftSlope = localModel_->leftSlope_;
  double rightSlope = localModel_->rightSlope_;

  /* 
     For each polyhedron:
     Column for each variable in the LR + gamma 
     + 2 columns for each constraint,including the disjunction;
     Note: vars associated with = constraints are split into 2 vars
     Row for each variable in the LR + 2 gamma constraints + normalization
  */

  int numAuxRows(numRows - numOrigRows);
  //int numAuxRows(0);
  int numCGCols(0);
  numCGCols = numCols + 1+ 4 * numOrigRows + 4 + 2 * numAuxRows;
  int numCGRows(2 * numCols + 2 + 1);
  
  double * colUb = new double[numCGCols];
  double * colLb = new double[numCGCols];
  double * rowUb = new double[numCGRows];
  double * rowLb = new double[numCGRows];
  double * objCoeffs = new double[numCGCols];
  
  /* 
     variables are ordered: alpha, beta, gamma, u,v,w,z,etc 
     alpha, beta, and gamma are free, rest nonnegative
  */

  CoinFillN(colLb, numCols + 1, - cglpSolver->getInfinity());
  CoinFillN(colLb + numCols + 1, (numCGCols - (numCols + 1)), 0.0);

  CoinFillN(colUb, numCGCols, cglpSolver->getInfinity());

  CoinFillN(rowLb, numCGRows - 1, - cglpSolver->getInfinity());
  CoinFillN(rowUb, numCGRows - 1, 0.0);

  /* normalization constraint */
  rowLb[numCGRows - 1] = 1.0;
  rowUb[numCGRows - 1] = 1.0;

  int i(0), j(0);

  CoinZeroN(objCoeffs, numCGCols);

  /* alpha */
  for(i = 0; i < numULCols; i++)
    objCoeffs[i] = upperSol[i];

  /* beta */
  for(i = numULCols; i < numULCols + numLLCols; i++)
    objCoeffs[i] = lowerSol[i - numULCols];

  /* gamma */
  objCoeffs[numULCols + numLLCols] = - 1.0;

  CoinPackedMatrix * cglpMat = new CoinPackedMatrix(false, 0, 0);
  cglpMat->setDimensions(0, numCGCols);

  /* Set up the matrix for the CGLP */

  /* first, the rows constraining alpha */

  int rowIndex(0);
  int colIndex(0), insertIndex1(0), insertIndex2(0);
  int cnt(0);
  double value(0.0);  

  for(i = 0; i < numULCols; i++){
    
    colIndex = upperColInd[i];

    CoinPackedVector row1;
    CoinPackedVector row2;

    row1.insert(i, - 1.0); // alpha coefficient
    row2.insert(i, - 1.0); // alpha coefficient

    for(j = 0; j < numOrigRows; j++){

      rowIndex = j;
      value = matrix->getCoefficient(rowIndex, colIndex);
      
      insertIndex1 = numULCols + numLLCols + 1 + rowIndex + cnt;
        
      row1.insert(insertIndex1, value);
      row1.insert(insertIndex1 + 1, - value);

      //changed this 8/27 (sd)
      //insertIndex2 = numULCols + numLLCols + 1 + rowIndex + cnt 
      //+ 2 * numUpperRows + 4 * numLowerRows;
      insertIndex2 = numULCols + numLLCols + 1 + rowIndex + cnt 
	+ 2 * numUpperRows + 3 * numLowerRows + 1 + numAuxRows;
      
      row2.insert(insertIndex2, value);
      row2.insert(insertIndex2 + 1, - value);
      
      cnt++;
    }

    cnt = 0;

    for(j = 0; j < numLowerRows; j++){
      
      //matIndex = lowerRowInd[j];
      rowIndex = lowerRowInd[j];
      
      value = matrix->getCoefficient(rowIndex, colIndex);

      //changed this 8/27 (sd)
      //insertIndex1 = numULCols + numLLCols + 1 + 
      //2 * (numUpperRows + numLowerRows) + rowIndex - numUpperRows;
      insertIndex1 = numULCols + numLLCols + 1 + 
	2 * (numUpperRows + numLowerRows) + j;
      row1.insert(insertIndex1, value);
      
      insertIndex1 += numLowerRows;
      row1.insert(insertIndex1, - leftSlope * value);
      //row1.insert(insertIndex1, leftSlope * value);
     
      //changed this 8/27 
      //insertIndex2 = numULCols + numLLCols + 1 + 
      //2 * (numUpperRows + numLowerRows) + rowIndex
      //+ 2 * numUpperRows + 4 * numLowerRows - numUpperRows;
      insertIndex2 = numULCols + numLLCols + 1 + 
	2 * (numUpperRows + numLowerRows) + j
	+ 2 * numUpperRows + 4 * numLowerRows + numAuxRows;
      row2.insert(insertIndex2, - value);
      
      insertIndex2 += numLowerRows;
      row2.insert(insertIndex2, - rightSlope * value); 
      
    }
 
    for(j = numOrigRows; j < numRows; j++){

      rowIndex = j;
      
      value = matrix->getCoefficient(rowIndex, colIndex);
      
      //changed this 8/27 (sd)      
      //insertIndex1 = numULCols + numLLCols + 1 + 
      //2 * (numUpperRows + numLowerRows) + rowIndex 
      //- numUpperRows + numLowerRows;
      insertIndex1 = numULCols + numLLCols + 1 + 
      	2 * (numUpperRows + numLowerRows) + numLowerRows + 1 + rowIndex 
	- numOrigRows;
      
      row1.insert(insertIndex1, - value);

      //changed this 8/27 (sd)      
      //insertIndex2 = numULCols + numLLCols + 1 + 
      //2 * (numUpperRows + numLowerRows) + rowIndex
      //+ 2 * numUpperRows + 4 * numLowerRows 
      //- numUpperRows + numLowerRows;
      insertIndex2 = numULCols + numLLCols + 1 + 
	2 * (numUpperRows + numLowerRows) + numLowerRows + 1 
	+ 2 * numUpperRows + 3 * numLowerRows + 1 + numAuxRows 
	+ rowIndex - numOrigRows; 
      
      row2.insert(insertIndex2, - value);
      	
    }
 
    cglpMat->appendRow(row1);
    cglpMat->appendRow(row2);

  }

  /* then, the rows constraining beta */

  for(i = 0; i < numLLCols; i++){
    
    colIndex = lowerColInd[i];

    CoinPackedVector row1;
    CoinPackedVector row2;

    insertIndex1 = i + numULCols;
    row1.insert(insertIndex1, - 1.0); // beta coefficient

    insertIndex2 = i + numULCols;
    row2.insert(insertIndex1, - 1.0); // beta coefficient

    for(j = 0; j < numLowerRows; j++){

      rowIndex = lowerRowInd[j];

      value = matrix->getCoefficient(rowIndex, colIndex);
    
      //changed this 8/27 (sd)
      //insertIndex1 = numULCols + numLLCols + 1 
      //+ 2 * numUpperRows + rowIndex - numUpperRows;
      insertIndex1 = numULCols + numLLCols + 1 
	 + 2 * numUpperRows + j;
      
      row1.insert(insertIndex1, value);
      row1.insert(insertIndex1 + 1, - value);
      
      //changed this 8/27 (sd)
      //insertIndex2 = numULCols + numLLCols + 1 + rowIndex - numUpperRows 
      //+ 2 * numUpperRows + 2 * numUpperRows + 4 * numLowerRows;
      insertIndex2 = numULCols + numLLCols + 1 + j
	+ 4 * numUpperRows + 3 * numLowerRows + 1 + numAuxRows;
      
      row2.insert(insertIndex2, value);
      row2.insert(insertIndex2 + 1, - value);
    }
    
    
    value = lowerObjCoeffs[i];
    
    insertIndex1 = numULCols + numLLCols + 1 + 
      2 * (numUpperRows + numLowerRows) + numLowerRows;
    
    row1.insert(insertIndex1, - value);
    
    //changed this 8/27 (sd)
    //insertIndex2 = numULCols + numLLCols + 1 + 
    //4 * (numUpperRows + numLowerRows) + 3 * numLowerRows;
    insertIndex2 = numULCols + numLLCols + 1 + 
      4 * (numUpperRows + numLowerRows) + 2 * numLowerRows + 1 + numAuxRows;

    row2.insert(insertIndex2, - value);

    for(j = numOrigRows; j < numRows; j++){

      rowIndex = j;
      
      value = matrix->getCoefficient(rowIndex, colIndex);
    	
      //changed this 8/27 (sd)
      //insertIndex1 = numULCols + numLLCols + 1 + 
      //2 * (numUpperRows + numLowerRows) + numLowerRows + 1 + rowIndex 
      //- numUpperRows;
      insertIndex1 = numULCols + numLLCols + 1 + 
	2 * (numUpperRows + numLowerRows) + numLowerRows + 1 + rowIndex 
	- numOrigRows;
      
      row1.insert(insertIndex1, - value);
      
      //changed this 8/27 (sd)
      //insertIndex2 = numULCols + numLLCols + 1 + 
      //4 * (numUpperRows + numLowerRows) + 
      //3 * numLowerRows + 1 + rowIndex - numUpperRows;
      insertIndex2 = numULCols + numLLCols + 1 + 
	4 * (numUpperRows + numLowerRows) + 
	2 * numLowerRows + 2 + rowIndex - numOrigRows + numAuxRows;
            
      row2.insert(insertIndex2, - value);
      
    }

    cglpMat->appendRow(row1);
    cglpMat->appendRow(row2);
    
  }
  
  
  /* then, the rows constraining gamma */

  CoinPackedVector row1;
  CoinPackedVector row2;

  insertIndex1 = numULCols + numLLCols;   
  row1.insert(insertIndex1, 1.0); // gamma coefficient
  
  insertIndex2 = numULCols + numLLCols;
  row2.insert(insertIndex2, 1.0); // gammaa coefficient
  
  for(j = 0; j < numUpperRows; j++){
    
    value = rightHandSide[j];

    //changed this 8/27 (sd)
    //insertIndex1 = numULCols + numLLCols + 1 + j;
    insertIndex1 = numULCols + numLLCols + 1 + j + cnt;

    row1.insert(insertIndex1, - value);
    row1.insert(insertIndex1 + 1, value);

    //changed this 8/27 (sd)
    //insertIndex2 = numULCols + numLLCols + 1 + j
    //+ 2 * numUpperRows + 4 * numLowerRows;
    insertIndex2 = numULCols + numLLCols + 1 + j
      + 2 * numUpperRows + 3 * numLowerRows + 1 + numAuxRows + cnt;

    row2.insert(insertIndex2, - value);
    row2.insert(insertIndex2 + 1, value);
    
    cnt++;
  }

  cnt = 0;
  
  for(j = 0; j < numLowerRows; j++){
    
    value = rightHandSide[numUpperRows + j];
   
    //changed this 8/27 (sd)
    //insertIndex1 = numULCols + numLLCols + 1 + 2 * numUpperRows + j;
    insertIndex1 = numULCols + numLLCols + 1 + 2 * numUpperRows + j + cnt;

    row1.insert(insertIndex1, - value);
    row1.insert(insertIndex1 + 1, value);

    //changed this 8/27 (sd)
    //insertIndex2 = numULCols + numLLCols + 1 + 2 * numUpperRows + j
    //+ 2 * numUpperRows + 4 * numLowerRows;
    insertIndex2 = numULCols + numLLCols + 1 + 2 * numUpperRows + j
      + 2 * numUpperRows + 3 * numLowerRows + 1 + numAuxRows + cnt;

    row2.insert(insertIndex2, - value);
    row2.insert(insertIndex2 + 1, value);
    cnt++;    
  }

  cnt = 0;

  double mult1(0.0), mult2(0.0);
  
  for(i = 0; i < numULCols; i++){
    
    colIndex = upperColInd[i];
    
    for(j = 0; j < numLowerRows; j++){

      rowIndex = lowerRowInd[j];

      value = matrix->getCoefficient(rowIndex, colIndex);
      mult1 += value * upperSol[i];
    }
  }
  
  for(j = 0; j < numLLCols; j++){

    value = lowerObjCoeffs[j];
    mult2 += value * optLowerSol[j];

  }
    
  insertIndex1 = numULCols + numLLCols + 1 + 2 * (numUpperRows + numLowerRows); 
  
  row1.insert(insertIndex1, - mult1);
  
  insertIndex1 += numLowerRows;
  
  //row1.insert(insertIndex1, leftSlope * mult1 - mult2); 
  row1.insert(insertIndex1, leftSlope * mult1 + mult2); 
  
  //changed this 8/27 (sd)  
  //insertIndex2 = numULCols + numLLCols + 1 
  //+ 4 * (numUpperRows + numLowerRows) + 2 * numLowerRows; 
  insertIndex2 = numULCols + numLLCols + 1 
    + 4 * (numUpperRows + numLowerRows) + numLowerRows + 1 + numAuxRows; 
  
  row2.insert(insertIndex2, mult1);
  
  insertIndex2 += numLowerRows;
  
  //row2.insert(insertIndex2, rightSlope * mult1 - mult2); 
  row2.insert(insertIndex2, rightSlope * mult1 + mult2); 
  
  for(j = numOrigRows; j < numRows; j++){
    
    //value = rightHandSide[j];
    value = - rightHandSide[j];
  
    //changed this 8/27 (sd)
    //insertIndex1 = numULCols + numLLCols + 1 + 2 * numUpperRows + j
    //+ 2 * numLowerRows + numUpperRows + numLowerRows; 
    insertIndex1 = numULCols + numLLCols + 1 + 2 * numUpperRows 
      + 2 * numLowerRows + numUpperRows + 1 + j - numOrigRows; 
    
    row1.insert(insertIndex1, - value);

    //changed this 8/27 (sd)
    //insertIndex2 = numULCols + numLLCols + 1 + 2 * numUpperRows + j
    //+ 2 * numUpperRows + 4 * numLowerRows
    //+ 2 * numLowerRows + numUpperRows + numLowerRows;
    insertIndex2 = numULCols + numLLCols + 1 + 4 * numUpperRows
      + 6 * numLowerRows + 2 + j - numOrigRows + numAuxRows;

    row2.insert(insertIndex2, - value);

  }
  
  cglpMat->appendRow(row1);
  cglpMat->appendRow(row2);

  /* then a normalization constraint */

  CoinPackedVector row;

  for(i = numULCols + numLLCols + 1; i < numCGCols; i++)
    row.insert(i, 1.0);

  cglpMat->appendRow(row);

  cglpSolver->assignProblem(cglpMat, colLb, colUb, objCoeffs, rowLb, rowUb);

  if(0)
    cglpSolver->writeLp("cglp");

#ifndef COIN_HAS_SYMPHONY
  dynamic_cast<OsiClpSolverInterface *> 
     (cglpSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("prep_level", -1);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("verbosity", -2);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("max_active_nodes", 1);
#endif
  cglpSolver->initialSolve();
  
  if(cglpSolver->isProvenOptimal()){

    const double * cglpSol = cglpSolver->getColSolution();
    double cutViolation = cglpSolver->getObjValue();

    for(i = 0; i < numULCols; i++){
      cutVals[upperColInd[i]] = cglpSol[i];
      if(0)
	std::cout << upperColInd[i] << ": " << cglpSol[i] << std::endl;
    }

    for(i = 0; i < numLLCols; i++){
      cutVals[lowerColInd[i]] = cglpSol[numULCols + i];
      if(0){
	std::cout << lowerColInd[i] << ": " 
		  << cglpSol[numULCols + i] << std::endl;
      }
    }
    
    cutVals[numULCols + numLLCols] = cglpSol[numULCols + numLLCols];

    std::cout << "Violated inequality found, with violation of " 
	      << cutViolation << "." << std::endl;

  }
  else{

    std::cout << "CGLP failed to find a violated inequality." << std::endl;
    
  }

  delete cglpSolver;

  /* Return the entries of the deepest cut - alpha * x + beta * y >= gamma */
  return cutVals;

}

//#############################################################################
double *
MibSCutGenerator::findDeepestLandPCut_IncObj(double * upperSol, 
					     double * lowerSol,
					     double * optLowerSol)
{

  //NOTE: THIS IS ONLY CASE CASE OF THE CGLP (I.E. A^2 POS AS IN MIPINT)
  //      THIS ASSUMES INEQUALITY CONSTRAINTS
  //      SHOULD ADD A CHECK FOR THAT AND INTRODUCE +,- VARS FOR =-CONSTRAINTS

  //PROBABLY WANT TO ADD AN ARGUMENT OF UPPERSOL
  //THAT WAY CAN CALL THE SAME FUNCTION FOR BOTH THE CURRENT SOL
  //AND THE MAXIMAL VECTORS

  /* Construct the CGLP to find the deepest Lift and Project Cut */

  OsiSolverInterface * cglpSolver = new OsiClpSolverInterface();
  OsiSolverInterface * oSolver = localModel_->solver();

  int numOrigRows = localModel_->numOrigCons_;
  int numLowerRows = localModel_->lowerRowNum_;
  int numUpperRows = numOrigRows - numLowerRows;
  const int numCols = oSolver->getNumCols();
  const int numRows = oSolver->getNumRows();
  const CoinPackedMatrix * matrix = oSolver->getMatrixByCol();
  //const CoinPackedMatrix * matrix = oSolver->getMatrixByRow();
  const double * rightHandSide = oSolver->getRightHandSide();
  int * upperColInd = localModel_->getUpperColInd();
  int * lowerColInd = localModel_->getLowerColInd();
  int * lowerRowInd = localModel_->getLowerRowInd();
  int * upperRowInd = localModel_->getUpperRowInd();
  double * lowerObjCoeffs = localModel_->getLowerObjCoeffs();
  double lowerObjSense = localModel_->getLowerObjSense();
  double etol = localModel_->etol_;

  int numEntries(numCols + 1);
  double * cutVals = new double[numEntries];
  CoinZeroN(cutVals, numEntries);

  int numULCols = localModel_->getUpperDim();
  int numLLCols = localModel_->getLowerDim();

  //PROBABLY WANT TO CHANGE THIS TO BE AN ARGUMENT
  //double * upperSol = bS->upperSolutionOrd_; // UL portion from LR soln
  //double * lowerSol = bS->lowerSolutionOrd_; // LL portion from LR soln
  //double * optLowerSol = bS->optLowerSolution_; // optimal LL solution 

  /* 
     Column for each variable in the LR + gamma 
     + 1 column for each inequality constraint,including the disjunction
     + 2 columns for each equality constraint;
     Note: vars associated with = constraints are split into 2 vars
     Row for each variable in the LR + 2 gamma constraints + normalization
  */

  int numCGCols(0);
  int numAuxRows(numRows - numOrigRows);
  numCGCols = numCols + 1 + 2 * numOrigRows + 4 + 2 * numAuxRows;
  int numCGRows(2 * numCols + 2 + 1);
  

  double * colUb = new double[numCGCols];
  double * colLb = new double[numCGCols];
  double * rowUb = new double[numCGRows];
  double * rowLb = new double[numCGRows];
  double * objCoeffs = new double[numCGCols];
  
  /* 
     variables are ordered: alpha, beta, gamma, u,v,w,z,etc 
     alpha, beta, and gamma are free, rest nonnegative
  */

  CoinFillN(colLb, numCols + 1, - cglpSolver->getInfinity());
  CoinFillN(colLb + numCols + 1, (numCGCols - (numCols + 1)), 0.0);

  CoinFillN(colUb, numCGCols, cglpSolver->getInfinity());

  CoinFillN(rowLb, numCGRows - 1, - cglpSolver->getInfinity());
  CoinFillN(rowUb, numCGRows - 1, 0.0);

  /* normalization constraint */
  rowLb[numCGRows - 1] = 1.0;
  rowUb[numCGRows - 1] = 1.0;

  int i(0), j(0);

  CoinZeroN(objCoeffs, numCGCols);

  /* alpha */
  for(i = 0; i < numULCols; i++)
    objCoeffs[i] = upperSol[i];

  /* beta */
  for(i = numULCols; i < numULCols + numLLCols; i++)
    objCoeffs[i] = lowerSol[i - numULCols];

  /* gamma */
  objCoeffs[numULCols + numLLCols] = - 1.0;

  CoinPackedMatrix * cglpMat = new CoinPackedMatrix(false, 0, 0);
  cglpMat->setDimensions(0, numCGCols);

  /* Set up the matrix for the CGLP */

  /* first, the rows constraining alpha */

  int rowIndex(0);
  int colIndex(0), insertIndex1(0), insertIndex2(0);
  double value(0.0);  

  //matrix->dumpMatrix();

  for(i = 0; i < numULCols; i++){
    
    colIndex = upperColInd[i];

    CoinPackedVector row1;
    CoinPackedVector row2;

    row1.insert(i, 1.0); // alpha coefficient
    row2.insert(i, 1.0); // alpha coefficient
    /*
    for(j = 0; j < numOrigRows; j++){

      rowIndex = j;
      value = matrix->getCoefficient(rowIndex, colIndex);
      
      insertIndex1 = numULCols + numLLCols + 1 + rowIndex;
      
      row1.insert(insertIndex1, - value);
      //row1.insert(insertIndex1 + 1, value);
      
      insertIndex2 = numULCols + numLLCols + 1 + rowIndex 
	+ numUpperRows + numLowerRows + 2 + numAuxRows;
      
      row2.insert(insertIndex2, - value);
      //row2.insert(insertIndex2 + 1, value);
      
    }
    */
    for(j = 0; j < numUpperRows; j++){

      rowIndex = upperRowInd[j];
      value = matrix->getCoefficient(rowIndex, colIndex);
      
      insertIndex1 = numULCols + numLLCols + 1 + rowIndex;
      
      row1.insert(insertIndex1, - value);
      //row1.insert(insertIndex1 + 1, value);
      
      insertIndex2 = numULCols + numLLCols + 1 + rowIndex 
	+ numUpperRows + numLowerRows + 2 + numAuxRows;
      
      row2.insert(insertIndex2, - value);
      //row2.insert(insertIndex2 + 1, value);
      
    }

    for(j = 0; j < numLowerRows; j++){

      rowIndex = lowerRowInd[j];
      value = matrix->getCoefficient(rowIndex, colIndex);
      
      insertIndex1 = numULCols + numLLCols + 1 + rowIndex;
      
      row1.insert(insertIndex1, -value);
      //row1.insert(insertIndex1 + 1, value);
      
      insertIndex2 = numULCols + numLLCols + 1 + rowIndex 
	+ numUpperRows + numLowerRows + 2 + numAuxRows;
      
      row2.insert(insertIndex2, -value);
      //row2.insert(insertIndex2 + 1, value);
      
    }

    //cnt = 0;

    //FIXME: SHOULD BE 1 IF < ETOL!
    //w variable
    if(upperSol[i] > etol)
      value = 0.0;
    else 
      value = 1.0;

    insertIndex1 = numULCols + numLLCols + 1 + 
      numUpperRows + numLowerRows;
    row1.insert(insertIndex1, - value);

    insertIndex2 = numULCols + numLLCols + 1 
      + 2 * (numLowerRows + numUpperRows) + 2 + numAuxRows;

    row2.insert(insertIndex2, value);

    //multipliers associated with previously-added cuts
    for(j = numOrigRows; j < numRows; j++){

      rowIndex = j;
      
      value = matrix->getCoefficient(rowIndex, colIndex);

      insertIndex1 = numULCols + numLLCols + 1 + 
	numUpperRows + numLowerRows + 2 + (rowIndex - numOrigRows);
      row1.insert(insertIndex1, -value);
      
      insertIndex2 = numULCols + numLLCols + 1 + 
	2 * (numUpperRows + numLowerRows + 2) 
	+ (rowIndex - numOrigRows) + numAuxRows; 
      row2.insert(insertIndex2, -value);
      	
    }
        
    cglpMat->appendRow(row1);
    cglpMat->appendRow(row2);

  }


  /* then, the rows constraining beta */

  for(i = 0; i < numLLCols; i++){
    
    colIndex = lowerColInd[i];

    CoinPackedVector row1;
    CoinPackedVector row2;

    insertIndex1 = i + numULCols;
    row1.insert(insertIndex1, 1.0); // beta coefficient

    insertIndex2 = i + numULCols;
    row2.insert(insertIndex1, 1.0); // beta coefficient

    for(j = 0; j < numUpperRows; j++){

      rowIndex = upperRowInd[j];

      value = matrix->getCoefficient(rowIndex, colIndex);
    
      insertIndex1 = numULCols + numLLCols + 1 
	+ rowIndex;
      
      row1.insert(insertIndex1, - value);
      //row1.insert(insertIndex1 + 1, value);
      
      insertIndex2 = numULCols + numLLCols + 1 
	+ rowIndex + numUpperRows + numLowerRows + 2 + numAuxRows;
      
      row2.insert(insertIndex2, - value);
      //row2.insert(insertIndex2 + 1, value);
    }

    for(j = 0; j < numLowerRows; j++){

      rowIndex = lowerRowInd[j];

      value = matrix->getCoefficient(rowIndex, colIndex);
    
      insertIndex1 = numULCols + numLLCols + 1 
	+ rowIndex;
      
      row1.insert(insertIndex1, -value);
      //row1.insert(insertIndex1 + 1, value);
      
      insertIndex2 = numULCols + numLLCols + 1 
	+ rowIndex + numUpperRows + numLowerRows + 2 + numAuxRows;
      
      row2.insert(insertIndex2, - value);
      //row2.insert(insertIndex2 + 1, value);
    }
    
    value = lowerObjCoeffs[i] * lowerObjSense;
    
    insertIndex1 = numULCols + numLLCols + 1 + 
      numUpperRows + numLowerRows + 1;

    row1.insert(insertIndex1, -value);

    //insertIndex2 = numULCols + numLLCols + 1 + 
    //4 * (numUpperRows + numLowerRows) + 3 * numLowerRows;

    //row2.insert(insertIndex2, - value);

    for(j = numOrigRows; j < numRows; j++){

      rowIndex = j;
      
      value = matrix->getCoefficient(rowIndex, colIndex);
	
      insertIndex1 = numULCols + numLLCols + 1 + 
	numUpperRows + numLowerRows + 2 + (rowIndex - numOrigRows);
      
      row1.insert(insertIndex1, - value);
      
      insertIndex2 = numULCols + numLLCols + 1 + 
	2 * (numUpperRows + numLowerRows + 2)
	+ (rowIndex - numOrigRows) + numAuxRows;
      
      row2.insert(insertIndex2, - value);
      
    }
    
    cglpMat->appendRow(row1);
    cglpMat->appendRow(row2);
    
  }

  /* then, the rows constraining gamma */

  CoinPackedVector row1;
  CoinPackedVector row2;

  insertIndex1 = numULCols + numLLCols;   
  row1.insert(insertIndex1, - 1.0); // gamma coefficient
  
  insertIndex2 = numULCols + numLLCols;
  row2.insert(insertIndex2, - 1.0); // gammaa coefficient
  
  for(j = 0; j < numUpperRows; j++){
    
    //value = rightHandSide[j];
    value = rightHandSide[upperRowInd[j]];

    insertIndex1 = numULCols + numLLCols + 1 + j;

    row1.insert(insertIndex1, value);
    //row1.insert(insertIndex1 + 1, - value);

    insertIndex2 = numULCols + numLLCols + 1 + j
      + numUpperRows + numLowerRows + 2 + numAuxRows;

    row2.insert(insertIndex2, value);
    //row2.insert(insertIndex2 + 1, - value);
    
  }
  
  //cnt = 0;

  for(j = 0; j < numLowerRows; j++){
    
    //value = rightHandSide[numUpperRows + j];
    value = rightHandSide[lowerRowInd[j]];
   
    insertIndex1 = numULCols + numLLCols + 1 + numUpperRows + j;

    row1.insert(insertIndex1, value);
    //row1.insert(insertIndex1 + 1, - value);

    insertIndex2 = numULCols + numLLCols + 1 
      + numUpperRows + numLowerRows + 2 + numUpperRows
      + numAuxRows + j;

    row2.insert(insertIndex2, value);
    //row2.insert(insertIndex2 + 1, - value);
    
  }

  double mult2(0.0);

  for(j = 0; j < numLLCols; j++){

    value = lowerObjCoeffs[j] * lowerObjSense;
    mult2 += value * optLowerSol[j];

  }

  insertIndex1 = numULCols + numLLCols + 1 + numUpperRows + numLowerRows + 1; 
  
  row1.insert(insertIndex1, mult2); 
  
  insertIndex2 = numULCols + numLLCols + 1 
    + 2 * (numUpperRows + numLowerRows) + 2 + numAuxRows;

  //row2.insert(insertIndex2, value);
  row2.insert(insertIndex2, - 1);

  for(j = numOrigRows; j < numRows; j++){
    
    value = rightHandSide[j];
  
    insertIndex1 = numULCols + numLLCols + 1 
      + numUpperRows + numLowerRows + 2 + (j - numOrigRows);
    
    row1.insert(insertIndex1, value);

    insertIndex2 = numULCols + numLLCols + 1 
      + 2 * (numUpperRows + numLowerRows + 2) 
      + (j - numOrigRows) + numAuxRows;

    row2.insert(insertIndex2, value);

  }

  cglpMat->appendRow(row1);
  cglpMat->appendRow(row2);

  /* then a normalization constraint */

  CoinPackedVector row;

  for(i = numULCols + numLLCols + 1; i < numCGCols; i++)
    row.insert(i, 1.0);

  cglpMat->appendRow(row);

  cglpSolver->assignProblem(cglpMat, colLb, colUb, objCoeffs, rowLb, rowUb);

  cglpSolver->setObjSense(-1); //maximization

  if(0)
    cglpSolver->writeLp("cglp");
  //cglpSolver->writeMps("cglp");

#ifndef COIN_HAS_SYMPHONY
  dynamic_cast<OsiClpSolverInterface *> 
     (cglpSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("prep_level", -1);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("verbosity", -2);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("max_active_nodes", 1);
#endif

  cglpSolver->initialSolve();

  if(cglpSolver->isProvenOptimal()){
    
    const double * cglpSol = cglpSolver->getColSolution();
    double cutViolation = cglpSolver->getObjValue();

    for(i = 0; i < numULCols; i++){
      cutVals[upperColInd[i]] = cglpSol[i];
      if(0)
	std::cout << upperColInd[i] << ": " << cglpSol[i] << std::endl;
    }
      
    for(i = 0; i < numLLCols; i++){
      cutVals[lowerColInd[i]] = cglpSol[numULCols + i];
      if(0){
	std::cout << lowerColInd[i] << ": " 
		  << cglpSol[numULCols + i] << std::endl;
      }
    }

    cutVals[numULCols + numLLCols] = cglpSol[numULCols + numLLCols];

    std::cout << "Violated inequality found, with violation of " 
	      << cutViolation << "." << std::endl;

  }
  else{

    std::cout << "CGLP failed to find a violated inequality." << std::endl;
    
  }

  delete cglpSolver;

  /* Return the entries of the deepest cut - alpha * x + beta * y >= gamma */
  return cutVals;

}
//#############################################################################
double *
MibSCutGenerator::findDeepestLandPCut1()
{
  // OLD FUNCTION.   
 
  /* Construct the CGLP to find the deepest Lift and Project Cut */

  OsiSolverInterface * cglpSolver = new OsiClpSolverInterface();
  //OsiSolverInterface * cglpSolver = new OsiCbcSolverInterface();
  //OsiSolverInterface * cglpSolver = new OsiSymSolverInterface();
  OsiSolverInterface * oSolver = localModel_->solver();

  int numOrigRows = localModel_->numOrigCons_;
  int numLowerRows = localModel_->lowerRowNum_;
  int numUpperRows = numOrigRows - numLowerRows;
  const int numCols = oSolver->getNumCols();
  const int numRows = oSolver->getNumRows();
  const CoinPackedMatrix * matrix = oSolver->getMatrixByCol();
  const double * matElements = matrix->getElements();
  const int * matIndices = matrix->getIndices();
  const int * matStarts = matrix->getVectorStarts();
  const double * rightHandSide = oSolver->getRightHandSide();
  MibSBilevel *bS = localModel_->bS_;
  int * upperColInd = localModel_->getUpperColInd();
  int * lowerColInd = localModel_->getLowerColInd();
  double * lowerObjCoeffs = localModel_->getLowerObjCoeffs();

  int numEntries(numCols + 1);
  double * cutVals = new double[numEntries];
  CoinZeroN(cutVals, numEntries);

  int numULCols = localModel_->getUpperDim();
  int numLLCols = localModel_->getLowerDim();
  double * upperSol = bS->upperSolutionOrd_; // UL portion from LR soln
  double * lowerSol = bS->lowerSolutionOrd_; // LL portion from LR soln
  double * optLowerSol = bS->optLowerSolutionOrd_; // optimal LL solution 

  /* the negative and positive slopes of the LL value function */
  double leftSlope = localModel_->leftSlope_;
  double rightSlope = localModel_->rightSlope_;

  /* 
     Column for each variable in the LR + gamma 
     + 2 columns for each constraint,including the disjunction;
     Note: vars associated with = constraints are split into 2 vars
     Row for each variable in the LR + 2 gamma constraints + normalization
  */

  int numCGCols(0);
  numCGCols = numCols + 1 + 4 * numOrigRows + 2 * (numRows - numOrigRows + 2);
  int numCGRows(2 * numCols + 2 + 1);
  
  int numAuxRows(numRows - numOrigRows);

  double * colUb = new double[numCGCols];
  double * colLb = new double[numCGCols];
  double * rowUb = new double[numCGRows];
  double * rowLb = new double[numCGRows];
  double * objCoeffs = new double[numCGCols];
  
  /* 
     variables are ordered: alpha, beta, gamma, u,v,w,z,etc 
     alpha, beta, and gamma are free, rest nonnegative
  */

  CoinFillN(colLb, numCols + 1, - cglpSolver->getInfinity());
  CoinFillN(colLb + numCols + 1, (numCGCols - (numCols + 1)), 0.0);

  CoinFillN(colUb, numCGCols, cglpSolver->getInfinity());

  CoinFillN(rowLb, numCGRows - 1, - cglpSolver->getInfinity());
  CoinFillN(rowUb, numCGRows - 1, 0.0);

  /* normalization constraint */
  rowLb[numCGRows - 1] = 1.0;
  rowUb[numCGRows - 1] = 1.0;

  int i(0), j(0), start(0), end(0);

  CoinZeroN(objCoeffs, numCGCols);

  /* alpha */
  for(i = 0; i < numULCols; i++)
    objCoeffs[i] = upperSol[i];

  /* beta */
  for(i = numULCols; i < numULCols + numLLCols; i++)
    objCoeffs[i] = lowerSol[i - numULCols];

  /* gamma */
  objCoeffs[numULCols + numLLCols] = - 1.0;

  CoinPackedMatrix * cglpMat = new CoinPackedMatrix(false, 0, 0);
  cglpMat->setDimensions(0, numCGCols);

  /* Set up the matrix for the CGLP */

  /* first, the rows constraining alpha */

  int colIndex(0), matIndex(0), insertIndex1(0), insertIndex2(0);
  int size(0), cnt(0);
  double value(0.0);  

  for(i = 0; i < numULCols; i++){
    
    colIndex = upperColInd[i];

    CoinPackedVector row1;
    CoinPackedVector row2;

    row1.insert(i, - 1.0); // alpha coefficient
    row2.insert(i, - 1.0); // alpha coefficient

    size = matrix->getVectorSize(colIndex);

    start = matStarts[colIndex];

    end = start + size;

    for(j = start; j < end; j++){

      matIndex = matIndices[j];
      if(matIndex < numOrigRows){
	
	value = matElements[matIndex + start];
	
	insertIndex1 = numULCols + numLLCols + 1 + matIndex + cnt;

	row1.insert(insertIndex1, value);
	row1.insert(insertIndex1 + 1, - value);

	insertIndex2 = numULCols + numLLCols + 1 + matIndex + cnt 
	  + 2 * numUpperRows + 4 * numLowerRows;

	row2.insert(insertIndex2, value);
	row2.insert(insertIndex2 + 1, - value);

	cnt++;
      }
    }
    cnt = 0;

    //FIXME:  THERE IS A BUG HERE
    // NEED TO ADD IN THE NUMBER OF CUTS THAT HAVE BEEN ADDED
    // TO THE INDICES BELOW
    // RIGHT NOW JUST USING NUM ORIGINAL ROWS
    // INDEX IS OFF
    // 8/26: IS THIS STILL TRUE?  SEEMS TO BE WORKING...

    for(j = start; j < end; j++){

       matIndex = matIndices[j];
       if((matIndex > numUpperRows - 1) && (matIndex < numOrigRows)){

	  value = matElements[matIndex + start];

	  insertIndex1 = numULCols + numLLCols + 1 + 
	    2 * (numUpperRows + numLowerRows) + matIndex - numUpperRows;
	  row1.insert(insertIndex1, value);
	  
	  insertIndex1 += numLowerRows;
	  row1.insert(insertIndex1, - leftSlope * value);

	  insertIndex2 = numULCols + numLLCols + 1 + 
	    2 * (numUpperRows + numLowerRows) + matIndex
	    + 2 * numUpperRows + 4 * numLowerRows - numUpperRows;
	  row2.insert(insertIndex2, - value);

	  insertIndex2 += numLowerRows;
	  row2.insert(insertIndex2, - rightSlope * value); 
       }
    }

    for(j = start; j < end; j++){

       matIndex = matIndices[j];
       if(matIndex > numOrigRows - 1){
	  value = matElements[matIndex + start];
	  
	  insertIndex1 = numULCols + numLLCols + 1 + 
	    2 * (numUpperRows + numLowerRows) + matIndex 
	    - numUpperRows + numLowerRows;
	  row1.insert(insertIndex1, - value);

	  // row1.insert(numULCols + numLLCols + 1 +  
	  //     2 * (numUpperRows + numLowerRows) 
	  //      + numLowerRows + index2 - numUpperRows + numLowerRows,
	  //     - leftSlope * value);
 
	  insertIndex2 = numULCols + numLLCols + 1 + 
	    2 * (numUpperRows + numLowerRows) + matIndex
	    + 2 * numUpperRows + 4 * numLowerRows 
	    - numUpperRows + numLowerRows;
	  row2.insert(insertIndex2, - value);

	  //row2.insert(numULCols + numLLCols + 1 +  
	  //     2 * (numUpperRows + numLowerRows) + numLowerRows 
	  //      + index2 + 2 * numUpperRows + 4 * numLowerRows 
	  //      - numUpperRows + numLowerRows, - rightSlope * value); 
       }
    }


    cglpMat->appendRow(row1);
    cglpMat->appendRow(row2);

  }

  /* then, the rows constraining beta */

  for(i = 0; i < numLLCols; i++){
    
    colIndex = lowerColInd[i];

    CoinPackedVector row1;
    CoinPackedVector row2;

    insertIndex1 = i + numULCols;
    row1.insert(insertIndex1, - 1.0); // beta coefficient

    insertIndex2 = i + numULCols;
    row2.insert(insertIndex1, - 1.0); // beta coefficient

    size = matrix->getVectorSize(colIndex);

    start = matStarts[colIndex];

    end = start + size;

    for(j = start; j < end; j++){

      matIndex = matIndices[j];

      //should this be searching lowerRowIndices?
      if(matIndex < numOrigRows){
	
	value = matElements[matIndex + start - numUpperRows];
	
	insertIndex1 = numULCols + numLLCols + 1 
	  + 2 * numUpperRows + matIndex - numUpperRows;

	row1.insert(insertIndex1, value);
	row1.insert(insertIndex1 + 1, - value);
	
	insertIndex2 = numULCols + numLLCols + 1 + matIndex - numUpperRows 
	  + 2 * numUpperRows + 2 * numUpperRows + 4 * numLowerRows;

	row2.insert(insertIndex2, value);
	row2.insert(insertIndex2 + 1, - value);
      }
    }

    
    value = lowerObjCoeffs[i];
    
    insertIndex1 = numULCols + numLLCols + 1 + 
      2 * (numUpperRows + numLowerRows) + numLowerRows;

    row1.insert(insertIndex1, - value);

    insertIndex2 = numULCols + numLLCols + 1 + 
      4 * (numUpperRows + numLowerRows) + 3 * numLowerRows;

    row2.insert(insertIndex2, - value);

    for(j = start; j < end; j++){

      matIndex = matIndices[j];

      if(matIndex > numOrigRows - 1){
	
	value = matElements[matIndex + start - numUpperRows];
	//row1.insert(numULCols + numLLCols + 1 + 2 * numUpperRows 
	//	    + index2 - numUpperRows + 1, value);
	
	insertIndex1 = numULCols + numLLCols + 1 + 
	  2 * (numUpperRows + numLowerRows) + numLowerRows + 1 + matIndex 
	  - numUpperRows;
	
	row1.insert(insertIndex1, - value);

	//row1.insert(numULCols + numLLCols + 1 + index2 + 2 * numUpperRows + 1
	//    - numUpperRows + 1, - value);
	//	row2.insert(numULCols + numLLCols + 1 + index2 - numUpperRows 
	//    + 2 * numUpperRows + 2 * numUpperRows 
	//    + 4 * numLowerRows + 1, value);
	
	insertIndex2 = numULCols + numLLCols + 1 + 
	  4 * (numUpperRows + numLowerRows) + 
	  3 * numLowerRows + 1 + matIndex - numUpperRows;

	row2.insert(insertIndex2, - value);
    
	//row2.insert(numULCols + numLLCols + 1 + index2  - numUpperRows 
	//    + 2 * numUpperRows + 1 + 2 * numUpperRows 
	//    + 4 * numLowerRows + 1, - value);
      }
    }

    cglpMat->appendRow(row1);
    cglpMat->appendRow(row2);

  }

  
  /* then, the rows constraining gamma */

  CoinPackedVector row1;
  CoinPackedVector row2;

  insertIndex1 = numULCols + numLLCols;   
  row1.insert(insertIndex1, 1.0); // gamma coefficient
  
  insertIndex2 = numULCols + numLLCols;
  row2.insert(insertIndex2, 1.0); // gammaa coefficient
  
  for(j = 0; j < numUpperRows; j++){
    
    value = rightHandSide[j];

    insertIndex1 = numULCols + numLLCols + 1 + j;

    row1.insert(insertIndex1, - value);
    row1.insert(insertIndex1 + 1, value);

    insertIndex2 = numULCols + numLLCols + 1 + j
      + 2 * numUpperRows + 4 * numLowerRows;

    row2.insert(insertIndex2, - value);
    row2.insert(insertIndex2 + 1, value);
    
  }
  
  for(j = 0; j < numLowerRows; j++){
    
    value = rightHandSide[numUpperRows + j];
   
    insertIndex1 = numULCols + numLLCols + 1 + 2 * numUpperRows + j;

    row1.insert(insertIndex1, - value);
    row1.insert(insertIndex1 + 1, value);

    insertIndex2 = numULCols + numLLCols + 1 + 2 * numUpperRows + j
      + 2 * numUpperRows + 4 * numLowerRows;

    row2.insert(insertIndex2, - value);
    row2.insert(insertIndex2 + 1, value);
    
  }

  double mult1(0.0), mult2(0.0);
  
  for(i = 0; i < numULCols; i++){
    
    colIndex = upperColInd[i];
    
    size = matrix->getVectorSize(colIndex);
    
    start = matStarts[colIndex];
    
    end = start + size;
    
    for(j = start; j < end; j++){
      
      matIndex = matIndices[j];
      if((matIndex > numUpperRows - 1) && (matIndex < numOrigRows)){
	value = matElements[matIndex + start];
	mult1 += value * upperSol[i];
	
      }
    }
  }
  
  for(j = 0; j < numLLCols; j++){
      
    //index2 = lowerColInd[j];
    value = lowerObjCoeffs[j];
    mult2 += value * optLowerSol[j];
  }
    

  insertIndex1 = numULCols + numLLCols + 1 + 2 * (numUpperRows + numLowerRows); 
  
  row1.insert(insertIndex1, - mult1);
  
  insertIndex1 += numLowerRows;
  
  row1.insert(insertIndex1, leftSlope * mult1 - mult2); 
  
  insertIndex2 = numULCols + numLLCols + 1 
    + 4 * (numUpperRows + numLowerRows) + 2 * numLowerRows; 

  row2.insert(insertIndex2, mult1);

  insertIndex2 += numLowerRows;

  row2.insert(insertIndex2, rightSlope * mult1 - mult2); 
  
  for(j = 0; j < numAuxRows; j++){
    
    value = rightHandSide[numOrigRows + j];
  
    insertIndex1 = numULCols + numLLCols + 1 + 2 * numUpperRows + j
      + 2 * numLowerRows + numUpperRows + numLowerRows; 
    
    row1.insert(insertIndex1, - value);

    //row1.insert(numULCols + numLLCols + 1 + 2 * numUpperRows + j + 1, value);
    
    insertIndex2 = numULCols + numLLCols + 1 + 2 * numUpperRows + j
      + 2 * numUpperRows + 4 * numLowerRows
      + 2 * numLowerRows + numUpperRows + numLowerRows;

    row2.insert(insertIndex2, - value);

    //row2.insert(numULCols + numLLCols + 1 + 2 * numUpperRows + j + 1
    //	+ 2 * numUpperRows + 4 * numLowerRows, value);
    
  }


  
  cglpMat->appendRow(row1);
  cglpMat->appendRow(row2);

  /* then a normalization constraint */

  CoinPackedVector row;

  for(i = numULCols + numLLCols + 1; i < numCGCols; i++)
    row.insert(i, 1.0);

  cglpMat->appendRow(row);

  cglpSolver->assignProblem(cglpMat, colLb, colUb, objCoeffs, rowLb, rowUb);

  if(0)
    cglpSolver->writeLp("cglp");
  //cglpSolver->writeMps("cglp");

#ifndef COIN_HAS_SYMPHONY
  dynamic_cast<OsiClpSolverInterface *> 
     (cglpSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("prep_level", -1);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("verbosity", -2);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (cglpSolver)->setSymParam("max_active_nodes", 1);
#endif

  cglpSolver->initialSolve();
  
  if(cglpSolver->isProvenOptimal()){

    const double * cglpSol = cglpSolver->getColSolution();
    double cutViolation = cglpSolver->getObjValue();
    /*
    for(i = 0; i < numEntries; i++)
      cutVals[i] = cglpSol[i];
    */

    for(i = 0; i < numULCols; i++)
      cutVals[upperColInd[i]] = cglpSol[i];

    for(i = 0; i < numLLCols; i++)
      cutVals[lowerColInd[i]] = cglpSol[numULCols + i];

    cutVals[numULCols + numLLCols] = cglpSol[numULCols + numLLCols];

    std::cout << "Violated inequality found, with violation of " 
	      << cutViolation << "." << std::endl;

  }
  else{

    std::cout << "CGLP failed to find a violated inequality." << std::endl;
    
  }

  delete cglpSolver;

  /* Return the entries of the deepest cut - alpha * x + beta * y >= gamma */
  return cutVals;

}

//#############################################################################
int
MibSCutGenerator::interdictionCuts(BcpsConstraintPool &conPool)
{

  /** Add specialized bilevel feasibility cuts, as appropriate **/

  OsiSolverInterface * solver = localModel_->solver();
  MibSBilevel *bS = localModel_->bS_;

  int useBendersInterdictionCut = 
     localModel_->MibSPar_->entry(MibSParams::useBendersInterdictionCut);

  int numCuts(0);
  int uN(localModel_->upperDim_);
  std::vector<int> indexList;
  std::vector<double> valsList;
  double cutub(- 1.0);
  double cutlb(- solver->getInfinity());

  if (bS->isUpperIntegral_){
     double etol(localModel_->etol_);
     const double * sol = solver->getColSolution();
     int * upperColInd = localModel_->getUpperColInd();
     
     int i(0), index(0);
     
     for(i = 0; i < uN; i++){
	index = upperColInd[i];
	indexList.push_back(index);
	if(sol[index] > etol){
	   valsList.push_back(1.0);
	   cutub += 1.0;
	}
	else{
	   valsList.push_back(- 1.0);
	}
     }

#if 0
     indexList.push_back(uN + lN);
     valsList.push_back(- 1.0);
#endif
     
     assert(indexList.size() == valsList.size());
     
     numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, false);
     
     indexList.clear();
     valsList.clear();
  }

#if 0
  double maxLowerObj(node->getLowerUB());
  double m(solver->getObjValue() - maxLowerObj);
  //double m(maxLowerObj - 
  cutub = m + maxLowerObj;

  for(i = 0; i < lN; i++){
    index = lowerColInd[i];
    if(fabs(lObjCoeffs[i]) != 0.0){
      indexList.push_back(index);
      valsList.push_back(lObjCoeffs[i]);
    }
  }
  
  if(fabs(m) != 0.0){
    indexList.push_back(uN + lN);
    valsList.push_back(m);
  }

  //for(i = 0; i < valsList.size(); i++){
  //  std::cout << "index: " << indexList.at(i) << std::endl;
  //  std::cout << "value: " << valsList.at(i);
  //}

  assert(indexList.size() == valsList.size());

  numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, false);
#endif

  if (useBendersInterdictionCut){
      numCuts += bendersInterdictionMultipleCuts(conPool);
  }

  return numCuts;

}

//#############################################################################
int
MibSCutGenerator::bendersBinaryCut(BcpsConstraintPool &conPool)
{
    bool allowRemoveCut(localModel_->MibSPar_->entry
			(MibSParams::allowRemoveCut));
    
    OsiSolverInterface *solver = localModel_->solver();
    int i(0), index(0), numCuts(0);
    double cutub(0.0), cutlb(-solver->getInfinity()), bigM(0.0);
    double lObjVal(localModel_->bS_->objVal_);
    double etol(localModel_->etol_);
    int uN(localModel_->getUpperDim());
    int lN(localModel_->getLowerDim());
    int *varType(localModel_->getVarType());
    int *upperColInd(localModel_->getUpperColInd());
    int *lowerColInd(localModel_->getLowerColInd());
    double *lObjCoeffs(localModel_->getLowerObjCoeffs());
    double lowerObjSense(localModel_->getLowerObjSense());
    const double *sol(solver->getColSolution());

    int useLinkingSolutionPool(localModel_->MibSPar_->entry
		   (MibSParams::useLinkingSolutionPool));

    MibSBilevel *bS = localModel_->bS_;

    std::vector<int> indexList;
    std::vector<double> valsList;

    if ((useLinkingSolutionPool == PARAM_ON &&
         bS->tagInSeenLinkingPool_ == MibSLinkingPoolTagIsNotSet) ||
        (useLinkingSolutionPool != PARAM_ON && bS->isLowerSolved_ == false)){
       goto TERM_BENDBIN;
    }
    
    if(!isBigMBendBinSet_){
      isBigMBendBinSet_ = findBigMBendersBinaryCut(bigMBendBin_);
      // YX: turn off the cut if bigM is not found
      if(!isBigMBendBinSet_){
        std::cout << "Warning: an error occurred when solving the bigM problem; ";
        std::cout << "Benders binary cut generator will be turned off.";
        std::cout << std::endl;
        localModel_->MibSPar_->setEntry(MibSParams::useBendersBinaryCut, PARAM_OFF);
        goto TERM_BENDBIN;
      }
    }

    bigM = bigMBendBin_ - lObjVal + 1;

    for(i = 0; i < uN; i++){
	index = upperColInd[i];
	if (varType[index] == MibSVarLinking){
           if (sol[index] < etol){
               if (localModel_->colSignsA2_[i] != MibSModel::colSignPositive){
                  indexList.push_back(index);
                  valsList.push_back(-bigM);
               }
           } else {
               if (localModel_->colSignsA2_[i] != MibSModel::colSignNegative){
                  indexList.push_back(index);
                  valsList.push_back(bigM);
                  cutub += bigM;
               }
           }
	}
    }

    for(i = 0; i < lN; i++){
	index = lowerColInd[i];
	if(fabs(lObjCoeffs[i]) > etol){
	    indexList.push_back(index);
	    valsList.push_back(lowerObjSense * lObjCoeffs[i]);
	}
    }

    cutub += lObjVal;

    assert(indexList.size() == valsList.size());
    numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, allowRemoveCut);

 TERM_BENDBIN:
    
    return numCuts;

}

//#############################################################################
bool
MibSCutGenerator::findBigMBendersBinaryCut(double &bigM)
{

    std::string feasCheckSolver =
	localModel_->MibSPar_->entry(MibSParams::feasCheckSolver);

    int maxThreadsLL = localModel_->MibSPar_->entry
	(MibSParams::maxThreadsLL);

    int whichCutsLL = localModel_->MibSPar_->entry
		    (MibSParams::whichCutsLL);
    
    OsiSolverInterface *oSolver = localModel_->solver();

    bool bigMFound(false);
    int i(0), intCnt(0), colIndex(0);
    int colNum(localModel_->getNumOrigVars());
    int lCols(localModel_->getLowerDim());
    double lObjSense(localModel_->getLowerObjSense());
    int *lowerColInd(localModel_->getLowerColInd());
    double *lObjCoeffs(localModel_->getLowerObjCoeffs());
    
    OsiSolverInterface * nSolver;
    double *objCoeffs = new double[colNum];
    int *integerVars = new int[colNum];
    CoinFillN(objCoeffs, colNum, 0.0);
    CoinFillN(integerVars, colNum, 0);

    if (feasCheckSolver == "Cbc"){
	nSolver = new OsiCbcSolverInterface();
    }else if (feasCheckSolver == "SYMPHONY"){
#ifdef COIN_HAS_SYMPHONY
	nSolver = new OsiSymSolverInterface();
#else
	throw CoinError("SYMPHONY chosen as solver, but it has not been enabled",
			"findBigMBendersBinaryCut", "MibSCutGenerator");
#endif
    }else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	nSolver = new OsiCpxSolverInterface();
#else
	throw CoinError("CPLEX chosen as solver, but it has not been enabled",
			"findBigMBendersBinaryCut", "MibSCutGenerator");
#endif
    }else{
	throw CoinError("Unknown solver chosen",
			"findBigMBendersBinaryCut", "MibSCutGenerator");
    }

    CoinPackedMatrix matrix = *localModel_->origConstCoefMatrix_;

    for(i = 0; i < colNum; i++){
	if(oSolver->isInteger(i)){
	    integerVars[intCnt] = i;
	    intCnt ++;
	}
    }

    for(i = 0; i < lCols; i++){
	colIndex = lowerColInd[i];
	objCoeffs[colIndex] = lObjCoeffs[i] * lObjSense;
    }
	

    nSolver->loadProblem(matrix, localModel_->getOrigColLb(), localModel_->getOrigColUb(),
			 objCoeffs, localModel_->getOrigRowLb(), localModel_->getOrigRowUb());

    for(i = 0; i < intCnt; i++){
	nSolver->setInteger(integerVars[i]);
    }

    nSolver->setObjSense(-1); //1 min; -1 max

    nSolver->setHintParam(OsiDoReducePrint, true, OsiHintDo);

    if (feasCheckSolver == "Cbc"){
	    dynamic_cast<OsiCbcSolverInterface *>
		(nSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
    }else if (feasCheckSolver == "SYMPHONY"){
#if COIN_HAS_SYMPHONY
	    sym_environment *env = dynamic_cast<OsiSymSolverInterface *>
		(nSolver)->getSymphonyEnvironment();
	    //Always uncomment for debugging!!
	    sym_set_int_param(env, "do_primal_heuristic", FALSE);
	    sym_set_int_param(env, "verbosity", -2);
	    sym_set_int_param(env, "prep_level", -1);
	    sym_set_int_param(env, "max_active_nodes", maxThreadsLL);
	    sym_set_int_param(env, "tighten_root_bounds", FALSE);
	    sym_set_int_param(env, "max_sp_size", 100);
	    sym_set_int_param(env, "do_reduced_cost_fixing", FALSE);
	    if (whichCutsLL == 0){
		sym_set_int_param(env, "generate_cgl_cuts", FALSE);
	    }else{
		sym_set_int_param(env, "generate_cgl_gomory_cuts", GENERATE_DEFAULT);
	    }
	    if (whichCutsLL == 1){
		sym_set_int_param(env, "generate_cgl_knapsack_cuts",
				  DO_NOT_GENERATE);
		sym_set_int_param(env, "generate_cgl_probing_cuts",
				  DO_NOT_GENERATE);
		sym_set_int_param(env, "generate_cgl_clique_cuts",
				  DO_NOT_GENERATE);
		sym_set_int_param(env, "generate_cgl_twomir_cuts",
				  DO_NOT_GENERATE);
		sym_set_int_param(env, "generate_cgl_flowcover_cuts",
				  DO_NOT_GENERATE);
	    }
#endif
    }else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	nSolver->setHintParam(OsiDoReducePrint);
	nSolver->messageHandler()->setLogLevel(0);
	    CPXENVptr cpxEnv =
		dynamic_cast<OsiCpxSolverInterface*>(nSolver)->getEnvironmentPtr();
	    assert(cpxEnv);
	    CPXsetintparam(cpxEnv, CPX_PARAM_SCRIND, CPX_OFF);
	    CPXsetintparam(cpxEnv, CPX_PARAM_THREADS, maxThreadsLL);
#endif
    }

    nSolver->branchAndBound();
    
    if (nSolver->isProvenOptimal()){
      bigM = nSolver->getObjValue();
      bigMFound = true;
    }
    else{
      // throw CoinError("BigM problem is unbounded (or other error occurs).",
      //   "findBigMBendersBinaryCut", "MibSCutGenerator");
      bigMFound = false;
    }

    delete nSolver;
    delete [] objCoeffs;
    delete [] integerVars;

    return bigMFound;
}

//#############################################################################
int
MibSCutGenerator::weakBendersBinaryCutCurrent(BcpsConstraintPool &conPool)
{

  /** Add specialized bilevel feasibility cuts, as appropriate **/

  //std::cout << "Generating MIPINT Cuts." << std::endl;

  OsiSolverInterface * solver = localModel_->solver();

  int numCuts(0);
  MibSBilevel * bS = localModel_->bS_;

  //double maxLowerObj(node->getLowerUB());
  double minLowerObj(solver->getInfinity());
  //double maxLowerObj = localModel_->lowerObjectiveBound(true);
  double etol(localModel_->etol_);
  int lN(localModel_->getLowerDim());
  int * lowerColInd = localModel_->getLowerColInd();
  double * lObjCoeffs = localModel_->getLowerObjCoeffs();
  const double * sol = solver->getColSolution();
  int uN(localModel_->upperDim_);
  int * upperColInd = localModel_->getUpperColInd();
  double lowerObjSense = localModel_->getLowerObjSense(); 

  /*double * tmpsol = new double[lN + uN];
  CoinZeroN(tmpsol, lN + uN);
  OsiSolverInterface * lSolver = bS->setUpModel(solver, 0, false, true, tmpsol);

#ifndef COIN_HAS_SYMPHONY
  dynamic_cast<OsiCbcSolverInterface *> 
     (lSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
  dynamic_cast<OsiSymSolverInterface *> 
     (lSolver)->setSymParam("prep_level", -1);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (lSolver)->setSymParam("verbosity", -2);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (lSolver)->setSymParam("max_active_nodes", 1);
#endif

  if(0)
    lSolver->writeLp("boundfinder");

  lSolver->branchAndBound();
  minLowerObj = lSolver->getObjValue();

  //if it's exactly zero, just add a little bit to comply with blis
  if(minLowerObj == 0.0)
  minLowerObj = minLowerObj + etol;*/

  if(0)
    std::cout << "minLowerObj " << minLowerObj << std::endl;

  double bigM(10000);
  int i(0), index(0);
  double cutub(0.0);
  double cutlb(- solver->getInfinity());
  std::vector<int> indexList;
  std::vector<double> valsList;

  for(i = 0; i < uN; i++){
    index = upperColInd[i];
    if(sol[index] < etol){
      indexList.push_back(index);
      //valsList.push_back(minLowerObj);
      valsList.push_back(-bigM);
    }
  }

  //double * optLowerSol = bS->optLowerSolution_; // optimal LL solution 
  
  for(i = 0; i < lN; i++){
    index = lowerColInd[i];
    //cutub += lObjCoeffs[i] * sol[index]; 
    if(fabs(lObjCoeffs[i]) > etol){
	//cutub += lObjCoeffs[i] * optLowerSol[i]; //should this be position? 
      indexList.push_back(index);
      valsList.push_back(lowerObjSense * lObjCoeffs[i]);
    }
  }

  cutub = bS->objVal_;


  assert(indexList.size() == valsList.size());

  //numCuts += addCut(conPool, cutlb, 
  //	    lowerObjSense * cutub, indexList, valsList, false);
  numCuts += addCut(conPool, cutlb, 
		    lowerObjSense * cutub, indexList, valsList, true);

  return numCuts;

}

//#############################################################################
int
MibSCutGenerator::weakBendersBinaryCutMaximal(BcpsConstraintPool &conPool)
{

  /** Add specialized bilevel feasibility cuts, as appropriate **/

  //std::cout << "Generating MIPINT Cuts." << std::endl;

  OsiSolverInterface * solver = localModel_->solver();

  int numCuts(0);
  MibSBilevel * bS = localModel_->bS_;
  //MibSTreeNode * node = 
  //dynamic_cast<MibSTreeNode *>(localModel_->activeNode_); 
  //double maxLowerObj(node->getLowerUB());
  double maxLowerObj(solver->getInfinity());
  //double maxLowerObj = localModel_->lowerObjectiveBound(true);
  double etol(localModel_->etol_);
  int lN(localModel_->getLowerDim());
  int * lowerColInd = localModel_->getLowerColInd();
  double * lObjCoeffs = localModel_->getLowerObjCoeffs();
  //const double * sol = solver->getColSolution();
  int uN(localModel_->upperDim_);
  int * upperColInd = localModel_->getUpperColInd();
  double lowerObjSense = localModel_->getLowerObjSense(); 

  //if we keep this as our big M, should move (same every time)
  double * tmpsol = new double[lN + uN];
  CoinZeroN(tmpsol, lN + uN);
  OsiSolverInterface * lSolver = bS->setUpModel(solver, tmpsol);
  delete [] tmpsol;

#ifndef COIN_HAS_SYMPHONY
  dynamic_cast<OsiCbcSolverInterface *> 
     (lSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
  dynamic_cast<OsiSymSolverInterface *> 
     (lSolver)->setSymParam("prep_level", -1);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (lSolver)->setSymParam("verbosity", -2);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (lSolver)->setSymParam("max_active_nodes", 1);
#endif
  
  //lSolver->setObjSense(lSolver->getObjSense());
  lSolver->branchAndBound();
  maxLowerObj = lSolver->getObjValue();

  int i(0), index(0);
  double cutub(0.0);
  double cutlb(- solver->getInfinity());
  std::vector<int> indexList;
  std::vector<double> valsList;

  if(0)
    std::cout << "maxLowerObj " << maxLowerObj << std::endl;

  const double * sol = findMaximalUpperSol(solver);

  //const double * maximalupper = findMaximalUpperSol(solver);

  if(!sol){

    return 0;
  }
  else{
  
      OsiSolverInterface * lSolver = bS->setUpModel(solver, sol);  

#ifndef COIN_HAS_SYMPHONY
    dynamic_cast<OsiCbcSolverInterface *> 
       (lSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
    dynamic_cast<OsiSymSolverInterface *> 
       (lSolver)->setSymParam("prep_level", -1);
    
    dynamic_cast<OsiSymSolverInterface *> 
       (lSolver)->setSymParam("verbosity", -2);
    
    dynamic_cast<OsiSymSolverInterface *> 
       (lSolver)->setSymParam("max_active_nodes", 1);
#endif

    lSolver->branchAndBound();

    const double * optLowerSol = lSolver->getColSolution();
    
    for(i = 0; i < uN; i++){
      index = upperColInd[i];
      if(sol[index] < etol){
	indexList.push_back(index);
	valsList.push_back(maxLowerObj);
      }
    }

    for(i = 0; i < lN; i++){
      index = lowerColInd[i];
      //cutub += lObjCoeffs[i] * sol[index]; 
      if(fabs(lObjCoeffs[i]) > etol){
	cutub += lObjCoeffs[i] * optLowerSol[i]; 
	indexList.push_back(index);
	valsList.push_back(lowerObjSense * lObjCoeffs[i]);
      }
    }
    
    assert(indexList.size() == valsList.size());
    
    //numCuts += addCut(conPool, cutlb, 
    //    lowerObjSense * cutub, indexList, valsList, false);
    numCuts += addCut(conPool, cutlb, 
		      lowerObjSense * cutub, indexList, valsList, true);

    maximalCutCount_++;

    delete [] sol;
    return numCuts;
  }

}

//#############################################################################
int
MibSCutGenerator::binaryCuts(BcpsConstraintPool &conPool)
{

   int useGeneralizedNoGoodCut 
      = localModel_->MibSPar_->entry(MibSParams::useGeneralizedNoGoodCut);
   
   int useBendersBinaryCut 
      = localModel_->MibSPar_->entry(MibSParams::useBendersBinaryCut);
   
   // YX: CAUTION! confirm the conditions before use; vars are int not bool  
   if(useGeneralizedNoGoodCut && !useBendersBinaryCut){
      return generalizedNoGoodCut(conPool) ? true : false;
   }
   else if(!useGeneralizedNoGoodCut && useBendersBinaryCut){
      return bendersBinaryCut(conPool) ? true : false;
   }else if(useGeneralizedNoGoodCut && useBendersBinaryCut){
      return (generalizedNoGoodCut(conPool) && 
              bendersBinaryCut(conPool)) ? true : false;
   }else{
      //std::cout << "No BINARY Cuts generated" << std::endl;
      return 0;
  }
}

//#############################################################################
int
MibSCutGenerator::bendersBinaryCutMaximal(BcpsConstraintPool &conPool)
{

  /** Add specialized bilevel feasibility cuts, as appropriate **/

  MibSBilevel * bS = localModel_->bS_;
  OsiSolverInterface * solver = localModel_->solver();

  const int numCols = solver->getNumCols();
  int i(0);
  int numCuts(0);
  double etol(localModel_->etol_);
  int uCols = localModel_->getUpperDim();
  int lCols = localModel_->getLowerDim();
 
  //ACTUALLY, WE WANT THE FULL SOLUTION FROM FIND MAXIMAL
  //THIS GIVES US A FULL CURRENT SOLUTION
  //THEN, WANT TO TAKE UPPER PORTION AND FIND OPTIMAL LL SOL
  //SHOULD BE USING setUpModel(solver, sol) (from MibSBilevel?)

  //figure out how these need to be ordered, cglp is expecting ordered sols

  const double * maximalupper = findMaximalUpperSol(solver);

  double * upperSol = new double[uCols];
  double * lowerSol = new double[lCols];
  double * optLowerSol = new double[lCols];
  CoinZeroN(upperSol, uCols);
  CoinZeroN(lowerSol, lCols);
  CoinZeroN(optLowerSol, lCols);

  /*  
  std::cout << "The maximal solution is: " << std::endl;

  for(i = 0; i < uCols; i++){
    upperSol[i] = maximalupper[uColInd[i]];
    std::cout << uColInd[i] << ": " << upperSol[i] << endl;
  }

  for(i = 0; i < uCols; i++){
    lowerSol[i] = maximalupper[lColInd[i]];
    std::cout << lColInd[i] << ": " << lowerSol[i] << endl;
  }
  */
    //double * lSol = new double[localModel_->getLowerDim()];
    //CoinZeroN(lSol, localModel_->getLowerDim());

  if(!maximalupper){

    return 0;
  }
  else{
  
      OsiSolverInterface * lSolver = bS->setUpModel(solver, maximalupper);  

#ifndef COIN_HAS_SYMPHONY
    dynamic_cast<OsiCbcSolverInterface *> 
       (lSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
    dynamic_cast<OsiSymSolverInterface *> 
       (lSolver)->setSymParam("prep_level", -1);
    
    dynamic_cast<OsiSymSolverInterface *> 
       (lSolver)->setSymParam("verbosity", -2);
    
    dynamic_cast<OsiSymSolverInterface *> 
       (lSolver)->setSymParam("max_active_nodes", 1);
#endif

    lSolver->branchAndBound();

    int lCols = localModel_->getLowerDim();
    
    //CoinCopyN(lSolver->getColSolution(), localModel_->getLowerDim(), lSol);
    for(i = 0; i < lCols; i++)
      optLowerSol[i] = lSolver->getColSolution()[i];

    double cutlb(- solver->getInfinity());
    double cutub(solver->getInfinity());
    
    std::vector<int> indexList;
    std::vector<double> valsList;
    
    //replace these with results from above
    //NOT CORRECT NOW
    //MibSBilevel * bS = localModel_->bS_; //not needed once fixed below
    //double * upperSol = bS->upperSolutionOrd_; // UL portion from LR soln
    //double * lowerSol = bS->lowerSolutionOrd_; // LL portion from LR soln
    //double * optLowerSol = bS->optLowerSolution_; // optimal LL solution 

    /* 
       returns a double with the values [alpha | beta | gamma]
       indexed 0..n1-1, n1..n1+n2-1, n1+n2
    */
    
    double * cutVals = findDeepestLandPCut_IncObj(upperSol, 
						  lowerSol, 
						  optLowerSol);  
    double val(0.0);
    
    /* find the nonzero entries */
    if(0)
      std::cout << "maximal solution." << std::endl;

    for(i = 0; i < numCols; i++){
      val = cutVals[i];
      if((val > etol) || (val < - etol)){
	// entry is nonzero
	indexList.push_back(i);
	if(0)
	  std::cout << "i: " << i << " -- "  << val << std::endl;
	valsList.push_back(val);
      }
    }
    
    cutub = cutVals[numCols]; //gamma

    if(0)
      std::cout << "cutub: " << cutub << std::endl;
    
    assert(indexList.size() == valsList.size());
    
    numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, true);
    
    delete [] cutVals;
    return numCuts;
  }

}

//#############################################################################
const double *
MibSCutGenerator::findMaximalUpperSol(OsiSolverInterface * si)
{

  OsiSolverInterface * maxSolver = new OsiCbcSolverInterface(si);

  int numCols = maxSolver->getNumCols();
  int numULCols = localModel_->getUpperDim();
  int * upperColInd = localModel_->getUpperColInd();

  //  double * maximalsol = new double[numCols];
  //CoinZeroN(maximalsol, numCols);

  int i(0);
  double * objectives = new double[numCols];
  CoinZeroN(objectives, numCols);

  //maximizing the sum of the upper-level variables 
  for(i = 0; i < numULCols; i++)
    objectives[upperColInd[i]] = 1.0;
 
  maxSolver->setObjective(objectives);
  maxSolver->setObjSense(-1); //maximization

#ifndef COIN_HAS_SYMPHONY
  dynamic_cast<OsiCbcSolverInterface *> 
     (maxSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
#else
  dynamic_cast<OsiSymSolverInterface *> 
     (maxSolver)->setSymParam("prep_level", -1);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (maxSolver)->setSymParam("verbosity", -2);
  
  dynamic_cast<OsiSymSolverInterface *> 
     (maxSolver)->setSymParam("max_active_nodes", 1);
#endif
    
  maxSolver->branchAndBound();
  //maxSolver->initialSolve();

  if(0)
    maxSolver->writeLp("maxsolver");

  if(maxSolver->isProvenOptimal()){

    double * maxsol = new double[maxSolver->getNumCols()];
    CoinCopyN(maxSolver->getColSolution(), maxSolver->getNumCols(), maxsol);
    
    if(1){
      std::cout << "Maximal UL Solution found; cardinality of " 
		<< maxSolver->getObjValue() << std::endl;
    }

    delete [] objectives;
    //delete maxSolver;

    return (maxsol);

  }
  else{

    std::cout << "Unable to find maximal solution." << std::endl;
    delete [] objectives;
    //delete maxSolver;
    return NULL;

  }


}

//#############################################################################
int
MibSCutGenerator::bendersBinaryCutCurrent(BcpsConstraintPool &conPool)
{

  /** Add specialized bilevel feasibility cuts, as appropriate **/

  OsiSolverInterface * solver = localModel_->solver();
  MibSBilevel * bS = localModel_->bS_;

  const int numCols = solver->getNumCols();
  int i(0);
  int numCuts(0);
  double etol(localModel_->etol_);
 
  double cutlb(- solver->getInfinity());
  double cutub(solver->getInfinity());

  std::vector<int> indexList;
  std::vector<double> valsList;

  double * upperSol = bS->upperSolutionOrd_; // UL portion from LR soln
  double * lowerSol = bS->lowerSolutionOrd_; // LL portion from LR soln
  double * optLowerSol = bS->optLowerSolutionOrd_; // optimal LL solution 

  /* 
     returns a double with the values [alpha | beta | gamma]
     indexed 0..n1-1, n1..n1+n2-1, n1+n2
  */

  double * cutVals = findDeepestLandPCut_IncObj(upperSol, 
						lowerSol, 
						optLowerSol);  
  double val(0.0);

  /* find the nonzero entries */

  for(i = 0; i < numCols; i++){
    val = cutVals[i];
    if((val > etol) || (val < - etol)){
      // entry is nonzero
      indexList.push_back(i);
      valsList.push_back(val);
    }
  }

  cutub = cutVals[numCols]; //gamma

  assert(indexList.size() == valsList.size());

  numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, true);

  delete [] cutVals;
  return numCuts;

}

//###########################################################################
int
MibSCutGenerator::noGoodCut(BcpsConstraintPool &conPool)
{

  /** Add specialized bilevel feasibility cuts, as appropriate **/

  //std::cout << "Generating No-Good Cuts." << std::endl;

  OsiSolverInterface * solver = localModel_->solver();

  int numCuts(0);
  double etol(localModel_->etol_);
  const double * sol = solver->getColSolution();
  int uN(localModel_->upperDim_);
  int * upperColInd = localModel_->getUpperColInd();
 
  int i(0), index(0);
  double cutub(- 1.0);
  double cutlb(- solver->getInfinity());
  std::vector<int> indexList;
  std::vector<double> valsList;

  for(i = 0; i < uN; i++){
    index = upperColInd[i];
    indexList.push_back(index);
    if(sol[index] > etol){
      valsList.push_back(1.0);
      cutub += 1.0;
    }
    else{
      valsList.push_back(- 1.0);
    }
  }

  assert(indexList.size() == valsList.size());

  numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, false);
  
  return numCuts;

}

//###########################################################################
int
MibSCutGenerator::bendersInterdictionOneCut(BcpsConstraintPool &conPool, double *lSolution)
{

  //MibSBranchingStrategy branchPar = static_cast<MibSBranchingStrategy>
  //    (localModel_->MibSPar_->entry(MibSParams::branchStrategy));

  bool allowRemoveCut(localModel_->MibSPar_->entry(MibSParams::allowRemoveCut));

  //when the branching strategy is fractional and the optimal
  //solution of relaxation is integer, we are forced to generate cut.
  /*if(branchPar != MibSBranchingStrategyFractional){
      if (localModel_->boundingPass_ > 1){
	  return 0;
      }
  }*/

  int i;
  int indexU(0), indexL(0);
  int numCuts(0);
  double etol(localModel_->etol_);
  int uN(localModel_->upperDim_);
  int * upperColInd = localModel_->getUpperColInd();
  int * lowerColInd = localModel_->getLowerColInd();
  double * lObjCoeffs = localModel_->getLowerObjCoeffs();
  double cutlb(-localModel_->solver()->getInfinity());
  double cutub(0.0);
  std::vector<int> indexList;
  std::vector<double> valsList;
  int bigM(10000);
  double valL, valU;

  // This exactly matches the form in the MibS cuts paper 
  for(i = 0; i < uN; i++){
      indexU = upperColInd[i];
      indexL = lowerColInd[i];
      cutub += lObjCoeffs[i] * lSolution[i];
      valU = 0;
      valL = lObjCoeffs[i];
      if(lSolution[i] > etol){
          if (localModel_->colSignsG2_[i] != MibSModel::colSignNegative){ 
             valU -= bigM;
          } else {
             valU += lObjCoeffs[i]*lSolution[i];
          }
      } else if (localModel_->colSignsG2_[i] == MibSModel::colSignPositive){
         valL -= lObjCoeffs[i];
      }
      //This case is in the paper, but it may not make sense in practice
      //It only helps if the coefficient is negative, but then the solution
      //lower-level solution could not be optimal anyway 
      //else if (localModel_->colSignsG2_[i] == MibSModel::colSignPositive &&
      //         lObjCoefficient < -etol){
      //   valL -= lObjCoeffs[i];
      //}


      if (valL){
         indexList.push_back(indexL);
         valsList.push_back(valL);
      }
      if (valU) {
         indexList.push_back(indexU);
         valsList.push_back(valU);
      }
  }
  assert(indexList.size() == valsList.size());
  numCuts += addCut(conPool, cutlb, cutub, indexList, valsList, allowRemoveCut);

  indexList.clear();
  valsList.clear();

  return numCuts;
}

//###########################################################################
int
MibSCutGenerator::bendersInterdictionMultipleCuts(BcpsConstraintPool &conPool)
{

  /** Add specialized bilevel feasibility cuts, as appropriate **/
  MibSBranchingStrategy branchPar = static_cast<MibSBranchingStrategy>
      (localModel_->MibSPar_->entry(MibSParams::branchStrategy));

  bool allowRemoveCut(localModel_->MibSPar_->entry(MibSParams::allowRemoveCut));

  //when the branching strategy is fractional (or lower) and the optimal
  //solution of relaxation is integer, we are forced to generate cut.
  if(branchPar == MibSBranchingStrategyLinking){
      if (localModel_->boundingPass_ > 1){
	  return 0;
      }
  }
   
  OsiSolverInterface * solver = localModel_->solver();

  const double *lpSol = solver->getColSolution();
  
  int numCuts(0);
  double etol(localModel_->etol_);
  int uN(localModel_->upperDim_);
  int * upperColInd = localModel_->getUpperColInd();
  int * lowerColInd = localModel_->getLowerColInd();
  double * lObjCoeffs = localModel_->getLowerObjCoeffs();
 
  int j(0);
  double cutub(solver->getInfinity());
  std::vector<int> indexList;
  std::vector<double> valsList;

  int indexU(0), indexL(0);

#if 0
  OsiSolverInterface * lSolver = localModel_->getMibSBilevel()->solver_;
  sym_environment *env = 
     dynamic_cast<OsiSymSolverInterface *>(lSolver)->getSymphonyEnvironment();  
  int sp_size(0);
  sym_get_sp_size(env, &sp_size);
  
  double ll_objval;
  double * ll_sol = new double[lN];

  for (i = 0; i < sp_size; i++){
     sym_get_sp_solution(env, i, ll_sol, &ll_objval);
     for(j = 0; j < uN; j++){
	indexU = upperColInd[j];
	indexL = lowerColInd[j];
	indexList.push_back(indexL);
	valsList.push_back(-lObjCoeffs[j]);
	if (ll_sol[j] > etol){
	   indexList.push_back(indexU);
	   valsList.push_back(-lObjCoeffs[j]);
	}
     }
     assert(indexList.size() == valsList.size());
     numCuts += addCut(conPool, -ll_objval, cutub, indexList, valsList, 
		       false);
     indexList.clear();
     valsList.clear();
  }

  delete[] ll_sol;
#endif

  std::vector<std::pair<AlpsKnowledge*, double> > solutionPool;
  localModel_->getKnowledgeBroker()->
     getAllKnowledges(AlpsKnowledgeTypeSolution, solutionPool);
  
  const double * sol; 
  double objval, lhs(0);
  BlisSolution* blisSol;
  std::vector<std::pair<AlpsKnowledge*, double> >::const_iterator si;
  for (si = solutionPool.begin(); si != solutionPool.end(); ++si){
     lhs = 0;
     blisSol = dynamic_cast<BlisSolution*>(si->first);
     sol = blisSol->getValues();
     objval = blisSol->getQuality();
     for(j = 0; j < uN; j++){
	indexU = upperColInd[j];
	indexL = lowerColInd[j];
	indexList.push_back(indexL);
	valsList.push_back(-lObjCoeffs[j]);
	lhs -= lObjCoeffs[j]*lpSol[indexL];
	if (sol[indexL] > etol){
	   indexList.push_back(indexU);
	   valsList.push_back(-lObjCoeffs[j]*sol[indexL]);
	   //lhs -= lObjCoeffs[j]*lpSol[indexU];
	   lhs -= lObjCoeffs[j]*sol[indexL]*lpSol[indexU];
	}
     }
     assert(indexList.size() == valsList.size());
     if (lhs - objval < -etol){
	 numCuts += addCut(conPool, objval, cutub, indexList, valsList,
			   allowRemoveCut);
     }
     indexList.clear();
     valsList.clear();
  }
  
  return numCuts;

}

//###########################################################################
// WARNING!! These cuts are not valid at the moment. Experiment gone wrong!
//###########################################################################
int
MibSCutGenerator::bendersZeroSumCuts(BcpsConstraintPool &conPool)
{

  if (localModel_->boundingPass_ > 1){
     return 0;
  }
   
  OsiSolverInterface * solver = localModel_->solver();

  const double *lpSol = solver->getColSolution();
  
  int numCuts(0);
  int uN(localModel_->upperDim_);
  int lN(localModel_->getLowerDim());
  int * lowerColInd = localModel_->getLowerColInd();
  const double * colUpper = solver->getColUpper();
  const double * colLower = solver->getColLower();
  double * lObjCoeffs = localModel_->getLowerObjCoeffs();
 
  int j(0);
  double cutub(solver->getInfinity());
  std::vector<int> indexList;
  std::vector<double> valsList;

  int indexL(0);

  std::vector<std::pair<AlpsKnowledge*, double> > solutionPool;
  localModel_->getKnowledgeBroker()->
     getAllKnowledges(AlpsKnowledgeTypeSolution, solutionPool);
  
  const double * sol; 
  double objval, lhs(0);
  BlisSolution* blisSol;
  std::vector<std::pair<AlpsKnowledge*, double> >::const_iterator si;
  for (si = solutionPool.begin(); si != solutionPool.end(); ++si){
     lhs = 0;
     blisSol = dynamic_cast<BlisSolution*>(si->first);
     sol = blisSol->getValues();
     objval = blisSol->getQuality();
     //Check to see if solution is feasible for current node 
     for (j = 0; j < uN+lN; j++){
	if (sol[j] > colUpper[j] || sol[j] < colLower[j]){
	   break;
	}
     }
     //Don't add the cut if we found infeasibility
     if (j < lN+uN){
	continue;
     }
     
     for(j = 0; j < lN; j++){
	indexL = lowerColInd[j];
	indexList.push_back(indexL);
	valsList.push_back(-lObjCoeffs[j]);
	lhs -= lObjCoeffs[j]*lpSol[indexL];
     }
     assert(indexList.size() == valsList.size());
     if (lhs < objval){
	numCuts += addCut(conPool, objval, cutub, indexList, valsList, 
			  false);
     }
     indexList.clear();
     valsList.clear();
  }

  return numCuts;

}

//###########################################################################
bool 
MibSCutGenerator::generateConstraints(BcpsConstraintPool &conPool)
{

  //FIXME: MAKE THIS MORE SIMPLE
  int numCuts(0);

  int cutStrategy =
    localModel_->MibSPar_->entry(MibSParams::miblpCutStrategy);

  int useLinkingSolutionPool(localModel_->MibSPar_->entry
                             (MibSParams::useLinkingSolutionPool));

  MibSTreeNode * node =
      dynamic_cast<MibSTreeNode *>(localModel_->activeNode_);

  if (!cutStrategy){
     // Don't generate cuts
     return false;
  }

  MibSBilevel *bS = localModel_->bS_;
  
  bool useBoundCut = 
     localModel_->MibSPar_->entry(MibSParams::useBoundCut);
  
  int useBendersInterdictionCut = 
     localModel_->MibSPar_->entry(MibSParams::useBendersInterdictionCut);
  
  MibSIntersectionCutType cutType(MibSIntersectionCutTypeNotSet);
  
  int useImprovingSolutionIC =
     localModel_->MibSPar_->entry(MibSParams::useImprovingSolutionIC);
  
  int useImprovingDirectionIC =
     localModel_->MibSPar_->entry(MibSParams::useImprovingDirectionIC);
  
  int useHypercubeIC =
     localModel_->MibSPar_->entry(MibSParams::useHypercubeIC);
  
  int useTenderIC =
     localModel_->MibSPar_->entry(MibSParams::useTenderIC);
  
  int useHybridIC =
     localModel_->MibSPar_->entry(MibSParams::useHybridIC);
  
  int useGeneralizedNoGoodCut = 
     localModel_->MibSPar_->entry(MibSParams::useGeneralizedNoGoodCut);
  
  int useBendersBinaryCut
     = localModel_->MibSPar_->entry(MibSParams::useBendersBinaryCut);
  
  int IDICGenStrategy =
     localModel_->MibSPar_->entry(MibSParams::IDICGenStrategy);
  
  int ISICGenStrategy =
     localModel_->MibSPar_->entry(MibSParams::ISICGenStrategy);
  
  double relaxedObjVal = localModel_->bS_->getLowerObj(
                         localModel_->solver()->getColSolution(),
                         localModel_->getLowerObjSense());

  bool haveSecondLevelSol = ((useLinkingSolutionPool == PARAM_ON &&
                              bS->isLinkVarsIntegral_ &&
                              bS->tagInSeenLinkingPool_ != MibSLinkingPoolTagIsNotSet &&
                              bS->tagInSeenLinkingPool_ != MibSLinkingPoolTagLowerIsInfeasible) ||
                             ((useLinkingSolutionPool != PARAM_ON ||
                               !bS->isLinkVarsIntegral_) &&
                              bS->isLowerSolved_ != false &&
                              bS->isProvenOptimal_ != false));
           
  int returnVal(0);
           
  if ((useBoundCut) && (localModel_->boundingPass_ <= 1)){
     
     int boundCutFreq(localModel_->MibSPar_->entry(MibSParams::boundCutFreq));
     
     int boundCutDepthLb(localModel_->MibSPar_->entry
                         (MibSParams::boundCutDepthLb));
     
     int boundCutDepthUb(localModel_->MibSPar_->entry
                         (MibSParams::boundCutDepthUb));
     
     int depth = static_cast<MibSTreeNode *>(localModel_->activeNode_)->getDepth();
     
     bool boundCutOptimal
        = localModel_->MibSPar_->entry(MibSParams::boundCutOptimal);
     
     int boundCutOptimalType =
        localModel_->MibSPar_->entry(MibSParams::boundCutOptimalType);
     
     useBoundCut = false;
     
     if((boundCutDepthLb >= 0) && (boundCutDepthUb >= 0)){
        if((depth >= boundCutDepthLb) && (depth <= boundCutDepthUb)){
           useBoundCut = true;
        }
     }
     else if(boundCutDepthLb >= 0){
        if(depth >= boundCutDepthLb){
           useBoundCut = true;
        }
     }
     else if(boundCutDepthUb >= 0){
        if(depth <= boundCutDepthUb){
           useBoundCut = true;
        }
     }
     else{
        useBoundCut = true;
     }
     
     if(node->getIndex() == 0){
        if((boundCutOptimal == true) &&
           (boundCutOptimalType == MibSBoundCutOptimalTypeParametric)){
           useBoundCut = true;
        }
     }
     
     if(useBoundCut == true){
        numCalledBoundCut_ ++;
     }
     
     if(((numCalledBoundCut_%boundCutFreq) == 0) && (useBoundCut == true)){
        double tmpArg1 = 0;
        bool tmpArg2 = false;
        boundCuts(conPool, NULL, tmpArg1, tmpArg2);
     }
  }
  
  if (bS->isIntegral_){

     if (localModel_->isInterdict_ && useBendersInterdictionCut == PARAM_ON &&
         haveSecondLevelSol){
        int bendersInterdictionCutType =
           localModel_->MibSPar_->entry(MibSParams::bendersInterdictionCutType);
        if(bendersInterdictionCutType == MibSBendersInterdictionCutTypeJustOneCut){
           returnVal = bendersInterdictionOneCut(conPool,
                                                bS->optLowerSolutionOrd_);
        }
        else{
           returnVal = bendersInterdictionMultipleCuts(conPool);
        }		  
        numCuts += returnVal;
        localModel_->counterBendersInterdict_ += returnVal;        
     }
     
     if (useImprovingSolutionIC == PARAM_ON){
        cutType = MibSIntersectionCutImprovingSolution;
        returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
        if (returnVal){
           localModel_->counterXYIntISIC_++;
        }else{
           localModel_->counterXYIntISICFail_++;
        }
        numCuts += returnVal;
     }
     
     if (useImprovingDirectionIC == PARAM_ON){
        cutType = MibSIntersectionCutImprovingDirection;
        localModel_->cutStats.intCalls++;
        returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
        localModel_->cutStats.intCallSuccess += returnVal;
        if (returnVal || localModel_->bS_->shouldPrune_){
           localModel_->counterXYIntIDIC_++;
        }else{
           localModel_->counterXYIntIDICFail_++;
        }
        numCuts += returnVal;
     }
     
     if (useHypercubeIC == PARAM_ON){
        cutType = MibSIntersectionCutHypercube;
        returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
        localModel_->counterHypercubeIC_ += returnVal;
        numCuts += returnVal;
     }
     
     if (useTenderIC == PARAM_ON){
        cutType = MibSIntersectionCutTender;
        numCuts += intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
     }
     
     if (useHybridIC == PARAM_ON){
        cutType = MibSIntersectionCutHybrid;
        numCuts += intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
     }
     
     if (useGeneralizedNoGoodCut == PARAM_ON){
        returnVal = generalizedNoGoodCut(conPool);
        localModel_->counterGeneralizedNoGood_ += returnVal;
        numCuts += returnVal;
     }
     
     if (useBendersBinaryCut == PARAM_ON &&
         relaxedObjVal > localModel_->bS_->objVal_ + localModel_->etol_){
        returnVal = bendersBinaryCut(conPool);
        localModel_->counterBendersBinary_ += returnVal;
        numCuts += returnVal;
     }
     
     returnVal = feasibilityCuts(conPool);
     localModel_->counterBendersInterdict_ += returnVal;
     numCuts += returnVal;

     //This return value indicates whether the relaxation needs to be re-solved
     //and should always be false (see BlisTreeNode.cpp)
     return (false);

  }else if (bS->isLinkVarsIntegral_){
     if (localModel_->isInterdict_ && useBendersInterdictionCut == PARAM_ON
         && haveSecondLevelSol){
        int bendersInterdictionCutType =
           localModel_->MibSPar_->entry(MibSParams::bendersInterdictionCutType);
        if(bendersInterdictionCutType == MibSBendersInterdictionCutTypeJustOneCut){
           returnVal = bendersInterdictionOneCut(conPool,
                                                bS->optLowerSolutionOrd_);
        }else{
           returnVal = bendersInterdictionMultipleCuts(conPool);
        }
        localModel_->counterBendersInterdict_ += returnVal;
        numCuts += returnVal;
        }		  
     if (useImprovingDirectionIC == PARAM_ON &&
         (IDICGenStrategy == MibSIDICGenStrategyLInt ||
          IDICGenStrategy == MibSIDICGenStrategyYLInt ||
          IDICGenStrategy == MibSIDICGenStrategyAlways ||
          (IDICGenStrategy == MibSIDICGenStrategyAlwaysRoot &&
           localModel_->activeNode_->getDepth() == 0))){
        cutType = MibSIntersectionCutImprovingDirection;
        localModel_->cutStats.fracCalls++;
        returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
        localModel_->cutStats.fracCallSuccess += returnVal;
        if (returnVal || localModel_->bS_->shouldPrune_){
           localModel_->counterLIntIDIC_++;
        }else{
           localModel_->counterLIntIDICFail_++;
        }
        numCuts += returnVal;
     }
     if (useImprovingSolutionIC == PARAM_ON &&
         (ISICGenStrategy == MibSISICGenStrategyLInt ||
          ISICGenStrategy == MibSISICGenStrategyYLInt ||
          ISICGenStrategy == MibSISICGenStrategyAlways ||
          (ISICGenStrategy == MibSISICGenStrategyAlwaysRoot &&
           localModel_->activeNode_->getDepth() == 0))){
        if (localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
            MibSBilevelFreeSetTypeISICWithLLOptSol && haveSecondLevelSol &&
            relaxedObjVal <= localModel_->bS_->objVal_ + localModel_->etol_){
           localModel_->counterLIntISICFail_++;
        }else if ((localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
                   MibSBilevelFreeSetTypeISICWithLLOptSol && haveSecondLevelSol) ||
                  localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
                  MibSBilevelFreeSetTypeISICWithNewLLSol){
           cutType = MibSIntersectionCutImprovingSolution;
           returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
           if (returnVal){
              localModel_->counterLIntISIC_++;
           }else{
              localModel_->counterLIntISICFail_++;
           }
           numCuts += returnVal;
        }
     }
     if (useHypercubeIC == PARAM_ON && haveSecondLevelSol){
        cutType = MibSIntersectionCutHypercube;
        returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
        localModel_->counterHypercubeIC_ += returnVal;
        numCuts += returnVal;
     }
     if (localModel_->allUpperBin_){
        //problem with binary UL variables and integer LL variables
        if (useGeneralizedNoGoodCut == PARAM_ON){
           returnVal = generalizedNoGoodCut(conPool);
           localModel_->counterGeneralizedNoGood_ += returnVal;
           numCuts += returnVal;
        }
        if (useBendersBinaryCut == PARAM_ON &&
            relaxedObjVal > localModel_->bS_->objVal_ + localModel_->etol_){
           returnVal = bendersBinaryCut(conPool);
           localModel_->counterBendersBinary_ += returnVal;
           numCuts += returnVal;
        }
     }

     //This return value indicates whether the relaxation needs to be re-solved
     //and should always be false (see BlisTreeNode.cpp)
     return (false);

  }else if (bS->isLowerIntegral_){
     if (useImprovingDirectionIC == PARAM_ON &&
        (IDICGenStrategy == MibSIDICGenStrategyYInt ||
         IDICGenStrategy == MibSIDICGenStrategyYLInt ||
         IDICGenStrategy == MibSIDICGenStrategyAlways ||
         (IDICGenStrategy == MibSIDICGenStrategyAlwaysRoot &&
              localModel_->activeNode_->getDepth() == 0))){
        cutType = MibSIntersectionCutImprovingDirection;
        localModel_->cutStats.fracCalls++;
        returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
        localModel_->cutStats.fracCallSuccess += returnVal;
        if (returnVal || localModel_->bS_->shouldPrune_){
           localModel_->counterYIntIDIC_++;
        }else{
           localModel_->counterYIntIDICFail_++;
     }
        numCuts += returnVal;
     }
     if (useImprovingSolutionIC == PARAM_ON &&
         (ISICGenStrategy == MibSISICGenStrategyYInt ||
          ISICGenStrategy == MibSISICGenStrategyYLInt ||
          ISICGenStrategy == MibSISICGenStrategyAlways ||
          (ISICGenStrategy == MibSISICGenStrategyAlwaysRoot &&
           localModel_->activeNode_->getDepth() == 0))){
        if (localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
            MibSBilevelFreeSetTypeISICWithLLOptSol && haveSecondLevelSol &&
            relaxedObjVal <= localModel_->bS_->objVal_ + localModel_->etol_){
           localModel_->counterYIntISICFail_++;
        }else if ((localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
                   MibSBilevelFreeSetTypeISICWithLLOptSol && haveSecondLevelSol) ||
                  localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
                  MibSBilevelFreeSetTypeISICWithNewLLSol){
        cutType = MibSIntersectionCutImprovingSolution;
           returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
           if (returnVal){
              localModel_->counterYIntISIC_++;
           }else{
              localModel_->counterYIntISICFail_++;
           }
           numCuts += returnVal;
        }
     }
  }else{
     if (useImprovingDirectionIC == PARAM_ON &&
         (IDICGenStrategy == MibSIDICGenStrategyAlways ||
          (IDICGenStrategy == MibSIDICGenStrategyAlwaysRoot &&
           localModel_->activeNode_->getDepth() == 0))){
        cutType = MibSIntersectionCutImprovingDirection;
        localModel_->cutStats.fracCalls++;
        returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
        localModel_->cutStats.fracCallSuccess += returnVal;
        if (returnVal || localModel_->bS_->shouldPrune_){
           localModel_->counterFracIDIC_++;
        }else{
           localModel_->counterFracIDICFail_++;
        }
        numCuts += returnVal;
     }
     if (useImprovingSolutionIC == PARAM_ON &&
         (ISICGenStrategy == MibSISICGenStrategyAlways ||
          (ISICGenStrategy == MibSISICGenStrategyAlwaysRoot &&
           localModel_->activeNode_->getDepth() == 0))){
        if (localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
            MibSBilevelFreeSetTypeISICWithLLOptSol && haveSecondLevelSol &&
            relaxedObjVal <= localModel_->bS_->objVal_ + localModel_->etol_){
           localModel_->counterFracISICFail_++;
        }else if ((localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
                   MibSBilevelFreeSetTypeISICWithLLOptSol && haveSecondLevelSol) ||
                  localModel_->MibSPar_->entry(MibSParams::bilevelFreeSetTypeISIC) ==
                  MibSBilevelFreeSetTypeISICWithNewLLSol){
           cutType = MibSIntersectionCutImprovingSolution;
           returnVal = intersectionCuts(conPool, bS->optLowerSolutionOrd_, cutType);
           if (returnVal){
              localModel_->counterFracISIC_++;
           }else{
              localModel_->counterFracISICFail_++;
           }
           numCuts += returnVal;
        }
     }
  }
  
  //delete sol;

  //This return value indicates whether the relaxation needs to be re-solved
  //and should always be false (see BlisTreeNode.cpp)
  return false;
}

//#############################################################################
int 
MibSCutGenerator::addCut(BcpsConstraintPool &conPool,
			 double cutlb, double cutub,
			 std::vector<int> & indexList, 
			 std::vector<double> &elementList,
			 bool removable)
{

   int size((int)indexList.size());
  int * indices = new int[size];
  double * elements = new double[size];
  int capacity(localModel_->solver()->getNumCols());

  int i(0);

  for(i = 0; i < size; i++){
    indices[i] = indexList.at(i);
    elements[i] = elementList.at(i);
  }

  OsiRowCut *cut = new OsiRowCut(cutlb, cutub, capacity, 
				 size, indices, elements);

  BlisConstraint *blisCon = BlisOsiCutToConstraint(cut);

  if(!removable)
    blisCon->setStatus(BCPS_NONREMOVALBE);
  
  conPool.addConstraint(blisCon);

  delete cut;
  return 1;

}

//#############################################################################
int *
MibSCutGenerator::getBindingCons()
{

   //std::string method = model_->bindingMethod_; 
   int method = localModel_->MibSPar_->entry(MibSParams::whichActiveConMethod);
   int * binding = NULL;

  if(method == 0){
     binding = getBindingConsSimple();
  }
  else if(method == 1){
     binding = getBindingConsBasis();
  }
  else{
     std::cout << "No method for binding constraint set." << std::endl;
     return NULL;
  }
  
  return binding;
  
}

//#############################################################################
int *
MibSCutGenerator::getBindingConsSimple()
{

  OsiSolverInterface * solver = localModel_->solver();

  const int numCols = solver->getNumCols();
  const int numRows = solver->getNumRows();
  const char * rowsense = solver->getRowSense();
  const double * rowrange = solver->getRowRange();
  const double * sol = solver->getColSolution();
  const double * rhs = solver->getRightHandSide();
  int i(0), index(0);
  double etol(localModel_->etol_);

  //FIXME: CHECK THIS
  const double * collb;
  const double * colub;

  if(localModel_->isRoot_){
    collb = localModel_->getSolver()->getColLower();
    colub = localModel_->getSolver()->getColUpper();
  }
  else{
    collb = solver->getColLower();
    colub = solver->getColUpper();
  }

  int *colStatus = new int[numCols];
  int *rowStatus = new int[numRows];
  solver->getBasisStatus(colStatus, rowStatus);

  /** Find all binding constraints at current solution **/

  int bindingCons(0);
  double slack(0.0);
  double upper(0.0);
  
  int * binding = new int[numRows + 2 * numCols];
  double * slackVal = new double[numRows + 2 * numCols];
  const double * rowActivity = solver->getRowActivity();
  int MAXCONS(numCols);
  //int MAXCONS(100);  

  CoinZeroN(binding, numRows + 2 * numCols);
  CoinFillN(slackVal, numRows + 2 * numCols, 0.0);
  
  for(i = 0; i < numRows; i++){
     
    if(1){//if(rowStatus[i] != 3) && (rowStatus[i] != 2)){
      if((rowsense[i] =='R') && (rowrange[i] < 0))
	slackVal[i] = - rhs[i] + rowActivity[i];
      else
	slackVal[i] = rhs[i] - rowActivity[i];
      
      slack = slackVal[i];
      
      switch(rowsense[i]){
      case 'L':
	if(slack > etol){
	  if(0) 
	    std::cout << "constraint " << i << " is not tight." << std::endl;
	  binding[i] = 0;
	}
	else if((slack > - etol) && (bindingCons < MAXCONS)){
	  if(0){
	    std::cout << "constraint " << i << " is tight." << std::endl;
	    std::cout << "status is " << rowStatus[i] << std::endl;
	  }
	  binding[i] = 1;
	  upper += rhs[i];
	  //upper += rhs[i] * solver->getRowPrice()[i];
	  bindingCons++;
	}
	break;
      case 'G':
	if(slack < - etol){
	  if(0) 
	    std::cout << "constraint " << i << " is not tight." << std::endl;
	  binding[i] = 0;
	}
	else if((slack < etol) && (bindingCons < MAXCONS)){
	  if(0){
	    std::cout << "constraint " << i << " is tight." << std::endl;
	    std::cout << "status is " << rowStatus[i] << std::endl;
	  }
	  binding[i] = 1;
	  upper -= rhs[i];
	  //upper -= rhs[i] * solver->getRowPrice()[i];
	  bindingCons++;
	}
	break;
      case 'E':
	if((slack < - etol) || (slack > etol)){
	  if(0) 
	    std::cout << "constraint " << i << " is not tight." << std::endl;
	  binding[i] = 0;
	}
	else if(bindingCons < MAXCONS){
	  if(0){
	    std::cout << "constraint " << i << " is tight." << std::endl;
	    std::cout << "status is " << rowStatus[i] << std::endl;
	  }
	  binding[i] = 1;
	  upper += rhs[i];
	  //upper += rhs[i] * solver->getRowPrice()[i];
	  bindingCons++;
	}
	break;
      case 'R':
	if(rowrange[i] < 0){
	  if((slack > rowrange[i] + etol) || (slack < - etol)){
	    //std::cout << "constraint " 
	    //	<< i << " is not tight." << std::endl;
	    binding[i] = 0;
	  }
	  else if(((slack > rowrange[i] - etol) || (slack < etol)) 
		  && (bindingCons < MAXCONS)){
	    if(0){
	      std::cout << "constraint " << i << " is tight." << std::endl;
	      std::cout << "status is " << rowStatus[i] << std::endl;
	    }	   
	    binding[i] = 1;
	    upper += rhs[i];
	    //upper += rhs[i] * solver->getRowPrice()[i];
	    bindingCons++;
	  }
	}
	else{
	  if((slack < rowrange[i] - etol) || (slack > etol)){
	    if(0)
	      std::cout << "constraint " 
			<< i << " is not tight." << std::endl;
	    binding[i] = 0;
	  }
	  else if(((slack < rowrange[i] + etol) || (slack > - etol)) 
		  && (bindingCons < MAXCONS)){
	    if(0){
	      std::cout << "constraint " << i << " is tight." << std::endl;
	      std::cout << "status is " << rowStatus[i] << std::endl;
	    }
	    binding[i] = 1;
	    upper += rhs[i];
	    //upper += rhs[i] * solver->getRowPrice()[i];
	    bindingCons++;
	  }
	}
	break;
      }
    }
  }

  double upSlack(0.0);
  double downSlack(0.0);

  for(i = 0; i < numCols; i++){
    if(0){
      std::cout << "status of column " << i << ": " 
		<< colStatus[i] << std::endl;
    }
    index = numRows + i;
   
    /*   
    if((fabs(colub[i] - collb[i]) < etol) && (colStatus[i] == 3)){
      if(1)
	std::cout << "col " << i << " is fixed with status." << colStatus[i] 
		  << std::endl;
      //binding[index] = 1;
      //upper += colub[i];
      //bindingCons++;
    }
    */
    //else{// 
    if(1){//if(colStatus[i] != 1){ 
      upSlack = colub[i] - sol[i];
      downSlack = sol[i] - collb[i];
      
      if((upSlack > - etol) && (upSlack < etol)){
	if(0){
	  std::cout << "upper bound " << i << " is tight." << std::endl;
	  std::cout << "status is " << colStatus[i] << std::endl;
	}
	binding[index] = 1;
	upper += colub[i];
	bindingCons++;
      }
      else if((downSlack > - etol) && (downSlack < etol)){
	if(0){
	  std::cout << "lower bound " << i << " is tight." << std::endl;
	  std::cout << "status is " << colStatus[i] << std::endl;
	}
	binding[index + numCols] = 1;
	upper -= collb[i];
	bindingCons++;
      }
    }
  }

  
  if(!bindingCons){
     std::cout << "No constraints are binding." << std::endl;
     //return 0;
     abort();
  }
  
  /** Set the upper bound for the current cut **/ 
  setCutUpperBound(upper);
  
  delete [] slackVal;  

  return binding;
  
}

//#############################################################################
int *
MibSCutGenerator::getBindingConsBasis()
{

  OsiSolverInterface * solver = localModel_->solver();

  const int numCols = solver->getNumCols();
  const int numRows = solver->getNumRows();
  const char * rowsense = solver->getRowSense();
  const double * collb = solver->getColLower();
  const double * colub = solver->getColUpper();
  const double * rhs = solver->getRightHandSide();
  int i(0), index(0);

  /** Find binding constraints at current solution using basis information **/

  int bindingCons(0);
  double upper(0.0);

  int * binding = new int[numRows + 2 * numCols];
  CoinZeroN(binding, numRows + 2 * numCols);

  CoinWarmStartBasis::Status rowStatus;
  CoinWarmStartBasis * ws = 
     dynamic_cast<CoinWarmStartBasis*>(solver->getWarmStart());
  
  for(i = 0; i < numRows; i++){
    
    rowStatus = ws->getArtifStatus(i);
    
     switch(rowsense[i]){
      case 'L':
	if(rowStatus == CoinWarmStartBasis::basic){
	  binding[i] = 0;
	}
	else{
	  //std::cout << "artificial " << i << " is nonbasic." << std::endl;
	  binding[i] = 1;
	  upper += rhs[i];
	  bindingCons++;
	}
	break;
      case 'G':
	if(rowStatus == CoinWarmStartBasis::basic){
	  binding[i] = 0;
	}
	else{
	  //std::cout << "artificial " << i << " is nonbasic." << std::endl;
	  binding[i] = 1;
	  upper -= rhs[i];
	  bindingCons++;
	}
	break;
      case 'E':
	if(rowStatus == CoinWarmStartBasis::basic){
	   binding[i] = 0;
	}
	else{
	  //std::cout << "artificial " << i << " is nonbasic." << std::endl;
	  binding[i] = 1;
	  upper += rhs[i];
	  bindingCons++;
	}
	break;
      case 'R':
	if(rowStatus == CoinWarmStartBasis::basic){
	   binding[i] = 0;
	}
	else{
	  //std::cout << "artificial " << i << " is nonbasic." << std::endl;
	  binding[i] = 1;
	  upper += rhs[i];
	  bindingCons++;
	}
	break;
     }
  }
  
  /** Find binding bounds at current solution **/

  const double * sol = solver->getColSolution();
  double etol(localModel_->etol_);

  double upSlack(0.0);
  double downSlack(0.0);
  
  for(i = 0; i < numCols; i++){
    index = numRows + i;
    upSlack = colub[i] - sol[i];
    downSlack = sol[i] - collb[i];
    
    if((upSlack > - etol) && (upSlack < etol)){
      //std::cout << "upper bound " << i << " is tight." << std::endl;
      binding[index] = 1;
      upper += colub[i];
      bindingCons++;
     }
    else if((downSlack > - etol) && (downSlack < etol)){
      binding[index + numCols] = 1;
      upper -= collb[i];
      bindingCons++;
    }
  }

  
  if(!bindingCons){
    std::cout << "Invalid basis." << std::endl;
    //return 0;
    abort();
  }
  
  /** Set the upper bound for the current cut **/ 
  setCutUpperBound(upper);
  
  return binding;

}

//#############################################################################
void
MibSCutGenerator::getLowerMatrices(bool getLowerConstCoefMatrix,
				   bool getA2Matrix, bool getG2Matrix)
{
    bool isLowerConstCoefMatrixSet(false), isMatrixA2Set(false), isMatrixG2Set(false);
    int i, j;
    int index(0), numElements(0), pos(0);
    int numCols(localModel_->getNumCols());
    int uCols(localModel_->getUpperDim());
    int lCols(localModel_->getLowerDim());
    int lRows(localModel_->getLowerRowNum());
    int *uColInd(localModel_->getUpperColInd());
    int *lColInd(localModel_->getLowerColInd());
    int *lRowInd(localModel_->getLowerRowInd());
    char *rowSense = localModel_->getOrigRowSense();
    CoinPackedMatrix origMatrix = *localModel_->getOrigConstCoefMatrix();

    CoinShallowPackedVector origRow;
    CoinPackedVector row;
    CoinPackedVector rowA2;
    CoinPackedVector rowG2;
    CoinPackedMatrix *matrixA2G2 = 0;
    CoinPackedMatrix *matrixA2 = 0;
    CoinPackedMatrix *matrixG2 = 0;

    if(localModel_->getLowerConstCoefMatrix()){
	isLowerConstCoefMatrixSet = true;
    }

    if(localModel_->getA2Matrix()){
	isMatrixA2Set = true;
    }

    if(localModel_->getG2Matrix()){
	isMatrixG2Set =true;
    }
    
    origMatrix.reverseOrdering();
    if((getLowerConstCoefMatrix) && (!isLowerConstCoefMatrixSet)){
	matrixA2G2 = new CoinPackedMatrix(false, 0, 0);
	matrixA2G2->setDimensions(0, numCols);
    }
    if((getA2Matrix) && (!isMatrixA2Set)){
	matrixA2 = new CoinPackedMatrix(false, 0, 0);
        matrixA2->setDimensions(0, uCols);
    }
    if((getG2Matrix) && (!isMatrixG2Set)){
	matrixG2 = new CoinPackedMatrix(false, 0, 0);
	matrixG2->setDimensions(0, lCols);
    }
    
    //extracting matrices A2G2, A2 and G2
    for(i = 0; i < lRows; i++){
	index = lRowInd[i];
	origRow = origMatrix.getVector(index);
	if(rowSense[index] == 'G'){
	    row = -1 * origRow;
	}
	else{
	    row = origRow;
	}
	if(matrixA2G2){
	    matrixA2G2->appendRow(row);
	}
	numElements = row.getNumElements();
	const int *indices = row.getIndices();
	const double *elements = row.getElements();
	for(j = 0; j < numElements; j++){
	    pos = localModel_->binarySearch(0, uCols -1, indices[j], uColInd);
	    if(pos >= 0){
		rowA2.insert(pos, elements[j]);
	    }
	    else{
		pos = localModel_->binarySearch(0, lCols -1, indices[j], lColInd);
		rowG2.insert(pos, elements[j]);
	    }
	}
	if(matrixA2){
	    matrixA2->appendRow(rowA2);
	}
	if(matrixG2){
	    matrixG2->appendRow(rowG2);
	}
	rowA2.clear();
	rowG2.clear();
    }

    if((getLowerConstCoefMatrix) && (matrixA2G2)){
	localModel_->setLowerConstCoefMatrix(matrixA2G2);
    }
    if((getA2Matrix) && (matrixA2)){
	localModel_->setA2Matrix(matrixA2);
    }
    if((getG2Matrix) && (matrixG2)){
	localModel_->setG2Matrix(matrixG2);
    }

}

//#############################################################################
/** The direction w in sparse form, with the lower-level rows and bounds that
    define its bilevel free set. G2w is the product of G2 and w **/
static IMPROVING_DIRECTION
makeImprovingDirection(const double *w, const double *G2w, int lRows, int lCols)
{
  const double zerotol(1e-5);
  IMPROVING_DIRECTION dir;

  for (int i = 0; i < lCols; i++){
    if (fabs(w[i]) > zerotol){
      dir.idx.push_back(i);
      dir.vals.push_back(w[i]);
    }
  }
  for (int i = 0; i < lRows; i++){
    if (G2w[i] > zerotol){
      dir.uselessIneqsIdx.push_back(i);
      dir.uselessIneqsVals.push_back(G2w[i]);
    }
  }
  for (size_t i = 0; i < dir.idx.size(); i++){
    // Upper bounds first, then lower bounds
    dir.uselessIneqsIdx.push_back(dir.idx[i] + lRows +
                                  (dir.vals[i] > 0 ? 0 : lCols));
    dir.uselessIneqsVals.push_back(fabs(dir.vals[i]));
  }
  for (size_t i = 0; i < dir.uselessIneqsVals.size(); i++){
    dir.quality += dir.uselessIneqsVals[i];
  }
  dir.numIneqs = dir.uselessIneqsVals.size();

  return dir;
}

//#############################################################################
/** Write w in the dense arrays that the cut is built from **/
static void
loadImprovingDirection(const IMPROVING_DIRECTION &w, double *uselessIneqs,
                       double *improvingDir, int lRows, int lCols)
{
  CoinZeroN(uselessIneqs, lRows + 2 * lCols);
  CoinZeroN(improvingDir, lCols);
  for (size_t i = 0; i < w.idx.size(); i++){
    improvingDir[w.idx[i]] = w.vals[i];
  }
  for (size_t i = 0; i < w.uselessIneqsIdx.size(); i++){
    uselessIneqs[w.uselessIneqsIdx[i]] = w.uselessIneqsVals[i];
  }
}

//#############################################################################
void
MibSCutGenerator::measureCut(const MibSRays &extRay, const int *isBasic,
                             const std::vector<double> &alpha,
                             int &numBlocked, double &depth) const
{
  double sumSquares(0.0);

  numBlocked = 0;
  for (size_t i = 0; i < alpha.size(); i++){
    if (alpha[i] < 0) continue;
    numBlocked++;
    double coeff = 1 / alpha[i];
    // intersectionCuts() lowers the coefficient of an integer nonbasic
    // variable to 1
    const int col = extRay.getOwnIndex(i);
    if (col >= 0 && isBasic[col] < 1 && localModel_->solver()->isInteger(col)){
      coeff = CoinMin(coeff, 1.0);
    }
    sumSquares += coeff * coeff;
  }
  depth = 1 / sqrt(sumSquares);
}

//#############################################################################
bool
MibSCutGenerator::chooseImprovingDirection(const MibSRays &extRay,
                                           const int *isBasic,
                                           double *uselessIneqs,
                                           double *improvingDir,
                                           int numStruct, int numNonBasic,
                                           double *lpSol,
                                           std::vector<double> &alpha,
                                           std::vector<std::vector<double> > &rowTimesRays)
{
  const int lCols(localModel_->getLowerDim());
  const int lRows(localModel_->getLowerRowNum());
  const size_t numCands(feasImprDirs_.size());

  if (numCands < 2){
    return getAlphaImprovingDirectionIC(extRay, uselessIneqs, improvingDir,
                                        numStruct, numNonBasic, lpSol, alpha,
                                        rowTimesRays);
  }

  size_t best(0);
  int numBlocked(0), bestNumBlocked(0);
  double depth(0.0), bestDepth(0.0);
  std::vector<double> candAlpha(numNonBasic);

  for (size_t c = 0; c < numCands; c++){
    loadImprovingDirection(feasImprDirs_[c], uselessIneqs, improvingDir,
                           lRows, lCols);
    if (!getAlphaImprovingDirectionIC(extRay, uselessIneqs, improvingDir,
                                      numStruct, numNonBasic, lpSol, candAlpha,
                                      rowTimesRays)){
      // No ray is blocked: the bilevel free set contains the whole cone, and
      // the node has been marked for pruning
      return false;
    }
    measureCut(extRay, isBasic, candAlpha, numBlocked, depth);
    if (c == 0 || numBlocked < bestNumBlocked ||
        (numBlocked == bestNumBlocked && depth > bestDepth)){
      best = c;
      bestNumBlocked = numBlocked;
      bestDepth = depth;
      alpha = candAlpha;
    }
  }
  loadImprovingDirection(feasImprDirs_[best], uselessIneqs, improvingDir,
                         lRows, lCols);

  return true;
}

//#############################################################################
bool
MibSCutGenerator::findImprovingDirectionInPool(double *uselessIneqs,
                                               double *improvingDir,
                                               const double *lpSol)
{
  const std::vector<IMPROVING_DIRECTION> &pool = localModel_->seenImprovingDirections;
  if (pool.empty()) return false;

  const double startTime(localModel_->broker_->subTreeTimer().getTime());
  const double etol(localModel_->etol_);
  const double infinity(localModel_->solver()->getInfinity());
  const int lCols(localModel_->getLowerDim());
  const int lRows(localModel_->getLowerRowNum());
  const int *lColInd(localModel_->getLowerColInd());
  const int *lRowInd(localModel_->getLowerRowInd());

  /** Slacks of the lower-level rows, upper bounds, and lower bounds **/
  std::vector<double> slack(lRows + 2 * lCols);
  localModel_->getLowerConstCoefMatrix()->times(lpSol, &slack[0]);
  for (int i = 0; i < lRows; i++){
    // Rows of type 'G' are stored with the opposite sign
    const int row = lRowInd[i];
    slack[i] = (localModel_->getOrigRowSense()[row] == 'G' ?
                -1 * localModel_->getOrigRowLb()[row] :
                localModel_->getOrigRowUb()[row]) - slack[i];
  }
  for (int i = 0; i < lCols; i++){
    const int col = lColInd[i];
    const double upper = localModel_->getOrigColUb()[col];
    slack[lRows + i] = (upper > infinity / 10) ? infinity : upper - lpSol[col];
    slack[lRows + lCols + i] = lpSol[col] - localModel_->getOrigColLb()[col];
  }

  /** Directions that are feasible here **/
  // The LP solution satisfies the lower-level constraints and all directions
  // in the pool are improving, so only the constraints that a direction moves
  // towards have to be checked. These are the ones stored with it.
  for (size_t p = 0; p < pool.size(); p++){
    const IMPROVING_DIRECTION &w = pool[p];
    bool isFeasible(true);
    for (size_t i = 0; i < w.uselessIneqsIdx.size() && isFeasible; i++){
      isFeasible = (w.uselessIneqsVals[i] - slack[w.uselessIneqsIdx[i]] <= etol);
    }
    if (isFeasible) feasImprDirs_.push_back(w);
  }

  const bool foundSolution(!feasImprDirs_.empty());
  localModel_->cutStats.poolCalls++;
  if (foundSolution){
    localModel_->cutStats.poolSuccess++;
    std::sort(feasImprDirs_.begin(), feasImprDirs_.end());
    loadImprovingDirection(feasImprDirs_[0], uselessIneqs, improvingDir,
                           lRows, lCols);
    // As for the local search: a feasible direction solves the problem
    localModel_->isImprovingDirectionProblemSolved = true;
    localModel_->isCutGenerationDone = true;
    localModel_->improvingDirectionFound = true;
  }
  // If there is none, nothing is proved, and the usual search follows
  localModel_->cutStats.cpuPool +=
    localModel_->broker_->subTreeTimer().getTime() - startTime;

  return foundSolution;
}

//#############################################################################
void
MibSCutGenerator::updateImprovingDirectionPool(const double *improvingDir)
{
  const double scoreDecay(0.999);
  std::vector<IMPROVING_DIRECTION> &pool = localModel_->seenImprovingDirections;
  const int lCols(localModel_->getLowerDim());
  const int lRows(localModel_->getLowerRowNum());
  const size_t maxSize(localModel_->MibSPar_->entry
                       (MibSParams::maxImprovingDirectionPoolSize));

  // The MILP solver returns integer values only up to a tolerance
  std::vector<double> w(lCols), G2w(lRows);
  for (int i = 0; i < lCols; i++){
    w[i] = floor(improvingDir[i] + 0.5);
  }
  localModel_->getG2Matrix()->times(&w[0], &G2w[0]);
  IMPROVING_DIRECTION dir = makeImprovingDirection(&w[0], &G2w[0], lRows, lCols);

  for (size_t p = 0; p < pool.size(); p++){
    pool[p].score *= scoreDecay;
  }

  size_t pos(std::find(pool.begin(), pool.end(), dir) - pool.begin());
  if (pos == pool.size()){
    // The pool is sorted, so the last direction has the lowest score
    if (pool.size() >= maxSize) pool.pop_back();
    pool.push_back(dir);
    pos = pool.size() - 1;
  }
  pool[pos].score += 1.0;
  for (; pos > 0 && pool[pos].score > pool[pos - 1].score; pos--){
    std::swap(pool[pos], pool[pos - 1]);
  }
}

//#############################################################################
/** Local search for improving feasible directions w. It builds w from unit
    steps +-e_j, and takes only steps that help: if a constraint is violated,
    one of the remaining steps must reduce its left-hand side, and if w is
    feasible but not improving, one must reduce the objective. A step is
    forbidden once its branch has been explored. So every improving feasible
    direction with at most k unit steps is found exactly once, unless the
    search stops at maxDirs directions or at the time limit. **/
class MibSLocalSearch {

 private:

   /** A step: variable and direction (+1 or -1) **/
   typedef std::pair<int, int> Step;

   const CoinPackedMatrix &G2_;
   const CoinPackedMatrix &G2ColOrd_;
   /** Lower-level objective, in minimization form **/
   std::vector<double> cost_;
   const double *wLb_;
   const double *wUb_;
   const double *rhs_;
   size_t maxDirs_;
   MibSModel *model_;
   std::vector<IMPROVING_DIRECTION> &dirs_;

   std::vector<double> w_;
   std::vector<double> G2w_;
   double objVal_;
   /** Violated constraints, and the position of each one in that list or -1 **/
   std::vector<int> violated_;
   std::vector<int> violatedPos_;
   std::vector<char> isForbidden_;
   /** Steps that the bounds allow from w = 0, and their lowest cost **/
   std::vector<Step> steps_;
   double minStepCost_;
   bool shouldStop_;
   bool isTimeLimReached_;
   int numCalls_;

   static const double zerotol_;

   int stepId(const Step &s) const { return 2 * s.first + (s.second < 0); }

   double stepCost(const Step &s) const { return s.second * cost_[s.first]; }

   /** Whether s is within the bounds, not forbidden, and does not undo a
       step already in w **/
   bool isAllowed(const Step &s) const {
      const double value = w_[s.first];
      return value * s.second > -zerotol_ && !isForbidden_[stepId(s)] &&
         (s.second > 0 ? value + 1 - wUb_[s.first] < zerotol_
                       : value - 1 - wLb_[s.first] > -zerotol_);
   }

   /** Update the list of violated constraints for row i **/
   void checkRow(int i){
      const bool isViolated = G2w_[i] - rhs_[i] > zerotol_;
      if (isViolated && violatedPos_[i] < 0){
         violatedPos_[i] = violated_.size();
         violated_.push_back(i);
      } else if (!isViolated && violatedPos_[i] >= 0){
         const int last = violated_.back();
         violated_[violatedPos_[i]] = last;
         violatedPos_[last] = violatedPos_[i];
         violated_.pop_back();
         violatedPos_[i] = -1;
      }
   }

   /** Add sign * s to w **/
   void move(const Step &s, int sign){
      const int dir = sign * s.second;
      const int *indices = G2ColOrd_.getIndices();
      const double *elements = G2ColOrd_.getElements();
      for (CoinBigIndex j = G2ColOrd_.getVectorFirst(s.first);
           j < G2ColOrd_.getVectorLast(s.first); ++j){
         G2w_[indices[j]] += dir * elements[j];
         checkRow(indices[j]);
      }
      w_[s.first] += dir;
      objVal_ += dir * cost_[s.first];
   }

   /** The violated constraint with the fewest nonzeros among the first few **/
   int chooseViolated() const {
      const size_t maxLook(4);
      int row = violated_[0];
      for (size_t i = 1; i < violated_.size() && i < maxLook; i++){
         if (G2_.getVectorSize(violated_[i]) < G2_.getVectorSize(row)){
            row = violated_[i];
         }
      }
      return row;
   }

   /** The steps to try from w when k steps are left **/
   std::vector<Step> candidateSteps(int k) const {
      std::vector<Step> cands;
      if (violated_.empty()){
         const bool isImproving = objVal_ < -zerotol_;
         for (size_t i = 0; i < steps_.size(); i++){
            if (isAllowed(steps_[i]) &&
                (isImproving || stepCost(steps_[i]) < -zerotol_)){
               cands.push_back(steps_[i]);
            }
         }
         return cands;
      }
      const int row = chooseViolated();
      const double excess = G2w_[row] - rhs_[row] - zerotol_;
      double maxDecrease(0.0);
      for (CoinBigIndex j = G2_.getVectorFirst(row);
           j < G2_.getVectorLast(row); ++j){
         const double coeff = G2_.getElements()[j];
         const Step s(G2_.getIndices()[j], coeff > 0 ? -1 : 1);
         if (!isAllowed(s)) continue;
         // The last step must make the row feasible and leave w improving
         if (k == 1 && (fabs(coeff) < excess ||
                        objVal_ + stepCost(s) >= -zerotol_)) continue;
         cands.push_back(s);
         maxDecrease = CoinMax(maxDecrease, fabs(coeff));
      }
      if (k * maxDecrease < excess) cands.clear();
      return cands;
   }

   void search(int k){
      // With a large k the search can take very long
      if ((++numCalls_ & 255) == 0 &&
          model_->getKnowledgeBroker()->subTreeTimer().getTime() >
          model_->AlpsPar()->entry(AlpsParams::timeLimit)){
         shouldStop_ = isTimeLimReached_ = true;
         return;
      }
      if (violated_.empty() && objVal_ < -zerotol_){
         dirs_.push_back(makeImprovingDirection(&w_[0], &G2w_[0], G2w_.size(),
                                                w_.size()));
         if (dirs_.size() >= maxDirs_){
            shouldStop_ = true;
            return;
         }
      }
      if (k == 0 || objVal_ + k * minStepCost_ >= -zerotol_) return;

      const std::vector<Step> cands = candidateSteps(k);
      size_t numTried(0);
      for (; numTried < cands.size() && !shouldStop_; numTried++){
         move(cands[numTried], 1);
         search(k - 1);
         move(cands[numTried], -1);
         isForbidden_[stepId(cands[numTried])] = 1;
      }
      for (size_t i = 0; i < numTried; i++){
         isForbidden_[stepId(cands[i])] = 0;
      }
   }

 public:

   MibSLocalSearch(MibSModel *model, const CoinPackedMatrix &G2ColOrd,
                    const double *wLb, const double *wUb, const double *rhs,
                    size_t maxDirs, std::vector<IMPROVING_DIRECTION> &dirs):
      G2_(*model->getG2Matrix()), G2ColOrd_(G2ColOrd),
      cost_(model->getLowerDim()), wLb_(wLb), wUb_(wUb), rhs_(rhs),
      maxDirs_(maxDirs), model_(model), dirs_(dirs),
      w_(model->getLowerDim(), 0.0), G2w_(model->getLowerRowNum(), 0.0),
      objVal_(0.0), violatedPos_(model->getLowerRowNum(), -1),
      isForbidden_(2 * model->getLowerDim(), 0), minStepCost_(0.0),
      shouldStop_(false), isTimeLimReached_(false), numCalls_(0)
   {
      assert(!G2_.isColOrdered());
      for (size_t j = 0; j < w_.size(); j++){
         cost_[j] = model->getLowerObjSense() * model->getLowerObjCoeffs()[j];
         for (int dir = 1; dir >= -1; dir -= 2){
            const Step s(j, dir);
            if (isAllowed(s)){
               steps_.push_back(s);
               minStepCost_ = CoinMin(minStepCost_, stepCost(s));
            }
         }
      }
      for (size_t i = 0; i < G2w_.size(); i++){
         checkRow(i);
      }
   }

   /** Search the directions with at most k unit steps and add them to dirs.
       Return whether the time limit was reached **/
   bool run(int k){
      search(k);
      return isTimeLimReached_;
   }
};

const double MibSLocalSearch::zerotol_ = 1e-5;

void printDirection(IMPROVING_DIRECTION w){
  std::cout << "-------------------\n";
  for (int i = 0; i < w.idx.size(); i++){
    std::cout << w.idx[i] << " : " << w.vals[i] << " ";
  }
  std::cout << "\n";
  std::cout << "uselessIneqs: " << w.numIneqs << ", qual: " << w.quality << "\n";
}

//#############################################################################
bool MibSCutGenerator::findImprovingDirectionLocalSearch(
                        double *uselessIneqs,
                        double *improvingDir,
                        double *lpSol, bool &isTimeLimReached)
{

  int i, idx;
  double zerotol(localModel_->etol_), quality(0);
  bool foundSolution(false), getA2G2Matrix(false), getG2Matrix(false);
  int colIndex;
  OsiSolverInterface *oSolver = localModel_->solver();
  double infinity(oSolver->getInfinity());
  int maxFeasIDs = localModel_->MibSPar_->entry(MibSParams::maxFeasImprovingDirections);

  int *lColIndices(localModel_->getLowerColInd());
  int *lRowIndices = localModel_->getLowerRowInd();
  int lCols(localModel_->getLowerDim());
  int lRows(localModel_->getLowerRowNum());
  double *llSol = new double[lCols];
  double *lObjCoeff(localModel_->getLowerObjCoeffs());
  double lObjSense(localModel_->getLowerObjSense()); // 1 min; -1 max
  double *rhs = new double[lRows];
  double *rowLb(localModel_->getOrigRowLb());
  double *rowUb(localModel_->getOrigRowUb());
  char *origRowSense(localModel_->getOrigRowSense());

  double *origColLb(localModel_->getOrigColLb());
  double *origColUb(localModel_->getOrigColUb());

  double *currColLb = new double[lCols];
	double *currColUb = new double[lCols];

  IMPROVING_DIRECTION ID;

  if(!localModel_->getLowerConstCoefMatrix()){
	  getA2G2Matrix = true;
  }

  if(!localModel_->getG2Matrix()){
	  getG2Matrix = true;
  }

  if((getA2G2Matrix) || (getG2Matrix)){
	  getLowerMatrices(getA2G2Matrix, false, getG2Matrix);
  }

  // We need Column Ordered G2
  if (!G2ColOrd_){
    // Always a copy, so that the destructor can delete it: G2 itself
    // belongs to the model.
    G2ColOrd_ = new CoinPackedMatrix(*localModel_->getG2Matrix());
    if (!G2ColOrd_->isColOrdered()){
      G2ColOrd_->reverseOrdering();
    }
  }

  
  CoinPackedMatrix *A2G2 = localModel_->getLowerConstCoefMatrix(); // A2G2
  double *AGxy = new double[lRows];
  A2G2->times(lpSol, AGxy);

  // LL constraints are always 'L'
  // modify rhs accordingly
  for (i = 0; i < lRows; i++)
  {
    idx = lRowIndices[i];
    if (origRowSense[idx] == 'G'){

      rhs[i] = -1 * rowLb[idx] - AGxy[i];

    } else if (origRowSense[idx] == 'L') {

      rhs[i] = rowUb[idx] - AGxy[i];

    } else {
      assert(0);
    }
  }

  //filling col bounds
  CoinZeroN(currColLb, lCols);
	CoinFillN(currColUb, lCols, infinity);

  for(i = 0; i < lCols; i++){
    colIndex = lColIndices[i];
    currColLb[i] = origColLb[colIndex] - lpSol[colIndex];
    currColUb[i] = origColUb[colIndex] - lpSol[colIndex];
    if(origColUb[colIndex] >  (infinity/10)){
      currColUb[i] = infinity;
    }
	}

  for (i = 0; i < lCols; i++){
    idx = lColIndices[i];
    llSol[i] = lpSol[idx];
  }

  const int k(localModel_->MibSPar_->entry(MibSParams::maxNeighborhoodSize));

  double startTime(localModel_->broker_->subTreeTimer().getTime());

  MibSLocalSearch localSearch(localModel_, *G2ColOrd_, currColLb, currColUb,
                              rhs, maxFeasIDs, feasImprDirs_);
  isTimeLimReached = localSearch.run(k);
  foundSolution = (feasImprDirs_.size() > 0);
  if (isTimeLimReached){
    localModel_->setTimeLimitReached();
  }

  double endTime(localModel_->broker_->subTreeTimer().getTime());

  double elapsedTime = endTime - startTime;

  localModel_->cutStats.cpuLocalSearch += elapsedTime;

  int branchPar = localModel_->MibSPar_->entry(MibSParams::branchStrategy);

  localModel_->cutStats.localSearchCalls++;
  if (foundSolution){
    localModel_->cutStats.localSearchSuccess++;

#ifdef DEBUG_IMPROV_DIR

    CoinPackedMatrix *G2 = localModel_->getG2Matrix();

    std::sort(feasImprDirs_.begin(), feasImprDirs_.end());

    ID = feasImprDirs_[0];
    // printDirection(ID);
    for (i = 0; i < ID.vals.size(); i++){
      idx = ID.idx[i];
      improvingDir[idx] = ID.vals[i];
    }

    for (i = 0; i < ID.uselessIneqsIdx.size(); i++){
      idx = ID.uselessIneqsIdx[i];
      uselessIneqs[idx] = ID.uselessIneqsVals[i];
    }

    bool isFeasible = true;
    double *G2w = new double[lRows];
    CoinZeroN(G2w, lRows);
    G2->times(improvingDir, G2w);

    // G2 * id <= b2 - A2x - G2y ?
    for (int i = 0; i < lRows; i++){
      if (G2w[i] - rhs[i] > zerotol){
        isFeasible = false;
        break;
      }
    }
    // G2 * id <= w ?
    for (int i = 0; i < lRows; i++){
      if (G2w[i] - uselessIneqs[i] > zerotol){
        isFeasible = false;
        break;
      }
    }

    //  id <= v ?
    // -id <= v ?
    for (int i = 0; i < lCols; i++){
      if (improvingDir[i] - uselessIneqs[lRows + i] > zerotol){
        isFeasible = false;
        break;
      }
      if (-improvingDir[i] - uselessIneqs[lRows + lCols + i] > zerotol){
        isFeasible = false;
        break;
      }
      if (!((improvingDir[i] >= currColLb[i] - zerotol) &&
            (improvingDir[i] <= currColUb[i] + zerotol))){
        isFeasible = false;
        break;
      }
    }

    delete[] G2w;

    if (!isFeasible){
      throw CoinError("The ID from LS is not feasible",
		                  "findImprovingDirectionLocalSearch", "MibSCutGenerator");
    }

#endif
  }

  startTime = localModel_->broker_->subTreeTimer().getTime();

  if (!foundSolution && !isTimeLimReached &&
      (((branchPar == MibSBranchingStrategyLinking) && 
        (localModel_->bS_->isLinkVarsFixed_)) ||
      ((branchPar == MibSBranchingStrategyFractional))) && 
        (localModel_->bS_->isIntegral_)) {
      // This point MUST be separated so call the TypeOptSol 
      // if TypeLocalSearch failed
      // std::cout << "Local search failed! Trying Watermelon...\n";
      startTime = localModel_->broker_->subTreeTimer().getTime();

      foundSolution = findLowerLevelSolImprovingDirectionIC(uselessIneqs, 
                        improvingDir, lpSol);

      endTime = localModel_->broker_->subTreeTimer().getTime();

      localModel_->cutStats.cpuMILP += endTime - startTime;

      localModel_->cutStats.MILPCalls++;
      
      if (foundSolution) {
        localModel_->cutStats.MILPSuccess++;
        IMPROVING_DIRECTION w;
        for (i = 0; i < lCols; i++){
          if (fabs(improvingDir[i]) > zerotol){
            w.idx.push_back(i);
            w.vals.push_back(improvingDir[i]);
          }
        }

        for (i = 0; i < lRows + 2 * lCols; i++){
          if (fabs(uselessIneqs[i]) > zerotol){
            w.uselessIneqsIdx.push_back(i);
            w.uselessIneqsVals.push_back(uselessIneqs[i]);
          }
        }

        for (i = 0; i < w.uselessIneqsVals.size(); i++){
          quality += w.uselessIneqsVals[i];
        }
        w.quality = quality;
        w.numIneqs = w.uselessIneqsVals.size();

        feasImprDirs_.push_back(w);
      } else {
        foundSolution = false;
        // This case may happen when we are using 
        // improvingDirections to check Bilevel Feasibility
        // and does not create issues
        // assert(0);
      }
  }

  if (foundSolution){

    // if the ID comes from the LS we have a proof of feasibility
    // for the IFD problem, then mark the ImprovingDirectionProblem
    // as solved
    localModel_->isImprovingDirectionProblemSolved = true;

    std::sort(feasImprDirs_.begin(), feasImprDirs_.end());

    ID = feasImprDirs_[0];
    // printDirection(ID);
    for (i = 0; i < ID.vals.size(); i++){
      idx = ID.idx[i];
      improvingDir[idx] = ID.vals[i];
    }

    for (i = 0; i < ID.uselessIneqsIdx.size(); i++){
      idx = ID.uselessIneqsIdx[i];
      uselessIneqs[idx] = ID.uselessIneqsVals[i];
    }
  } 

  delete[] AGxy;
  delete[] llSol;
  delete[] currColLb;
  delete[] currColUb;
  delete[] rhs;

  localModel_->isCutGenerationDone = true;
  localModel_->improvingDirectionFound = foundSolution;

  return foundSolution;
}
