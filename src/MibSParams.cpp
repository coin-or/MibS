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

#include "MibSParams.hpp"
#include "MibSConstants.hpp"
#include "MibSModel.hpp"

using std::make_pair;

void 
MibSParams::createKeywordList() {
   
   //--------------------------------------------------------
   // Create the list of keywords for parameter file reading
   //--------------------------------------------------------
   
   //--------------------------------------------------------
   // BoolPar
   //--------------------------------------------------------
  
   keys_.push_back(make_pair(std::string("MibS_useValFuncCut"),
			     AlpsParameter(AlpsBoolPar, useValFuncCut)));

   keys_.push_back(make_pair(std::string("MibS_useBoundCut"),
			     AlpsParameter(AlpsBoolPar, useBoundCut)));
   
   keys_.push_back(make_pair(std::string("MibS_boundCutOptimal"),
			     AlpsParameter(AlpsBoolPar, boundCutOptimal)));
   
   keys_.push_back(make_pair(std::string("MibS_boundCutRelaxUpper"),
			     AlpsParameter(AlpsBoolPar, boundCutRelaxUpper)));

   keys_.push_back(make_pair(std::string("MibS_useIpBound"),
			     AlpsParameter(AlpsBoolPar, useIpBound)));
   
   keys_.push_back(make_pair(std::string("MibS_isBilevelBranchProb"),
			     AlpsParameter(AlpsBoolPar, isBilevelBranchProb)));

   keys_.push_back(make_pair(std::string("MibS_warmStartLL"),
			     AlpsParameter(AlpsBoolPar, warmStartLL)));

   keys_.push_back(make_pair(std::string("MibS_doDualFixing"),
			     AlpsParameter(AlpsBoolPar, doDualFixing)));
   
   keys_.push_back(make_pair(std::string("MibS_turnOffDefaultCuts"),
			     AlpsParameter(AlpsBoolPar, turnOffDefaultCuts)));
   //legacy parameter name
   keys_.push_back(make_pair(std::string("MibS_turnOffOtherCuts"),
			     AlpsParameter(AlpsBoolPar, turnOffDefaultCuts)));

   keys_.push_back(make_pair(std::string("MibS_printProblemInfo"),
			     AlpsParameter(AlpsBoolPar, printProblemInfo)));

   keys_.push_back(make_pair(std::string("MibS_allowRemoveCut"),
			     AlpsParameter(AlpsBoolPar, allowRemoveCut)));

   keys_.push_back(make_pair(std::string("MibS_useNewPureIntCut"),
			     AlpsParameter(AlpsBoolPar, useNewPureIntCut)));

   keys_.push_back(make_pair(std::string("MibS_printParameters"),
			     AlpsParameter(AlpsBoolPar, printParameters)));

   keys_.push_back(make_pair(std::string("MibS_solveInstance"),
			     AlpsParameter(AlpsBoolPar, solveInstance)));

   //--------------------------------------------------------
   // BoolArrayPar
   //--------------------------------------------------------
   
   //--------------------------------------------------------
   // Int Parameters
   //--------------------------------------------------------
   
   //keys_.push_back(make_pair(std::string("MibS_verbosity"),
   //		    AlpsParameter(AlpsIntPar, verbosity)));
   
   keys_.push_back(make_pair(std::string("MibS_whichActiveConMethod"),
			     AlpsParameter(AlpsIntPar, 
					   whichActiveConMethod)));
   
   keys_.push_back(make_pair(std::string("MibS_maxNumActiveCons"),
			     AlpsParameter(AlpsIntPar, maxNumActiveCons)));
   
   //Might want to make this a string param
   keys_.push_back(make_pair(std::string("MibS_bilevelProblemType"),
			     AlpsParameter(AlpsIntPar, bilevelProblemType)));

   keys_.push_back(make_pair(std::string("MibS_bilevelCutTypes"),
			     AlpsParameter(AlpsIntPar, bilevelCutTypes)));
   
   keys_.push_back(make_pair(std::string("MibS_miblpCutStrategy"),
			     AlpsParameter(AlpsIntPar, miblpCutStrategy)));

   keys_.push_back(make_pair(std::string("MibS_objBoundStrategy"),
			     AlpsParameter(AlpsIntPar, objBoundStrategy)));

   keys_.push_back(make_pair(std::string("MibS_milpCutStrategy"),
			     AlpsParameter(AlpsIntPar, milpCutStrategy)));

   keys_.push_back(make_pair(std::string("MibS_blisBranchStrategy"),
			     AlpsParameter(AlpsIntPar, blisBranchStrategy)));
   
   keys_.push_back(make_pair(std::string("MibS_branchStrategy"),
			     AlpsParameter(AlpsIntPar, branchStrategy)));
 
   keys_.push_back(make_pair(std::string("MibS_upperFileFormat"),
			     AlpsParameter(AlpsIntPar, upperFileFormat)));

   keys_.push_back(make_pair(std::string("MibS_maxThreadsLL"),
			     AlpsParameter(AlpsIntPar, maxThreadsLL)));

   keys_.push_back(make_pair(std::string("MibS_whichCutsLL"),
			     AlpsParameter(AlpsIntPar, whichCutsLL)));

   keys_.push_back(make_pair(std::string("MibS_usePreprocessor"),
			     AlpsParameter(AlpsIntPar, usePreprocessor)));
   
   keys_.push_back(make_pair(std::string("MibS_useLowerObjHeuristic"),
			     AlpsParameter(AlpsIntPar, useLowerObjHeuristic)));

   keys_.push_back(make_pair(std::string("MibS_useObjCutHeuristic"),
			     AlpsParameter(AlpsIntPar, useObjCutHeuristic)));

   keys_.push_back(make_pair(std::string("MibS_useWSHeuristic"),
			     AlpsParameter(AlpsIntPar, useWSHeuristic)));

   keys_.push_back(make_pair(std::string("MibS_useGreedyHeuristic"),
			     AlpsParameter(AlpsIntPar, useGreedyHeuristic)));

   keys_.push_back(make_pair(std::string("MibS_useIntegerNoGoodCut"),
			     AlpsParameter(AlpsIntPar, useIntegerNoGoodCut)));
   //legacy parameter name
   keys_.push_back(make_pair(std::string("MibS_usePureIntegerCut"),
			     AlpsParameter(AlpsIntPar, useIntegerNoGoodCut)));

   keys_.push_back(make_pair(std::string("MibS_useNoGoodCut"),
			     AlpsParameter(AlpsIntPar, useNoGoodCut)));
   //legacy parameter name
   keys_.push_back(make_pair(std::string("MibS_useGeneralNoGoodCut"),
			     AlpsParameter(AlpsIntPar, useGeneralizedNoGoodCut)));
   keys_.push_back(make_pair(std::string("MibS_useGeneralizedNoGoodCut"),
			     AlpsParameter(AlpsIntPar, useGeneralizedNoGoodCut)));
   
   keys_.push_back(make_pair(std::string("MibS_useBendersBinaryCut"),
			     AlpsParameter(AlpsIntPar, useBendersBinaryCut)));
   //legacy parameter name
   keys_.push_back(make_pair(std::string("MibS_useIncObjCut"),
			     AlpsParameter(AlpsIntPar, useBendersBinaryCut)));

   keys_.push_back(make_pair(std::string("MibS_useBendersInterdictionCut"),
			     AlpsParameter(AlpsIntPar, useBendersInterdictionCut)));
   //legacy parameter name
   keys_.push_back(make_pair(std::string("MibS_useBendersCut"),
			     AlpsParameter(AlpsIntPar, useBendersInterdictionCut)));

   keys_.push_back(make_pair(std::string("MibS_bendersInterdictionCutType"),
			     AlpsParameter(AlpsIntPar, bendersInterdictionCutType)));
   //legacy parameter name
   keys_.push_back(make_pair(std::string("MibS_bendersCutType"),
			     AlpsParameter(AlpsIntPar, bendersInterdictionCutType)));

   keys_.push_back(make_pair(std::string("MibS_useImprovingSolutionIC"),
			     AlpsParameter(AlpsIntPar, useImprovingSolutionIC)));
   //legacy paramter name
   keys_.push_back(make_pair(std::string("MibS_useTypeIC"),
			     AlpsParameter(AlpsIntPar, useImprovingSolutionIC)));

   keys_.push_back(make_pair(std::string("MibS_ISICGenStrategy"),
			     AlpsParameter(AlpsIntPar, ISICGenStrategy)));

   keys_.push_back(make_pair(std::string("MibS_useImprovingDirectionIC"),
			     AlpsParameter(AlpsIntPar, useImprovingDirectionIC)));
   //legacy parameter name
   keys_.push_back(make_pair(std::string("MibS_useTypeWatermelon"),
			     AlpsParameter(AlpsIntPar, useImprovingDirectionIC)));

   keys_.push_back(make_pair(std::string("MibS_IDICGenStrategy"),
			     AlpsParameter(AlpsIntPar, IDICGenStrategy)));

   keys_.push_back(make_pair(std::string("MibS_useTypeWatermelon"),
			     AlpsParameter(AlpsIntPar, useImprovingDirectionIC)));

   keys_.push_back(make_pair(std::string("MibS_useHypercubeIC"),
			     AlpsParameter(AlpsIntPar, useHypercubeIC)));

   keys_.push_back(make_pair(std::string("MibS_useTenderIC"),
			     AlpsParameter(AlpsIntPar, useTenderIC)));

   keys_.push_back(make_pair(std::string("MibS_useHybridIC"),
			     AlpsParameter(AlpsIntPar, useHybridIC)));

   keys_.push_back(make_pair(std::string("MibS_bilevelFreeSetTypeISIC"),
			     AlpsParameter(AlpsIntPar, bilevelFreeSetTypeISIC)));

   // feb233
   keys_.push_back(make_pair(std::string("MibS_improvingDirectionType"),
              AlpsParameter(AlpsIntPar, improvingDirectionType)));
   
   keys_.push_back(make_pair(std::string("MibS_maxNeighborhoodSize"),
              AlpsParameter(AlpsIntPar, maxNeighborhoodSize)));
   
   keys_.push_back(make_pair(std::string("MibS_maxFeasImprovingDirections"),
              AlpsParameter(AlpsIntPar, maxFeasImprovingDirections)));

   keys_.push_back(make_pair(std::string("MibS_useLocalSearchDepthLb"),
            AlpsParameter(AlpsIntPar, useLocalSearchDepthLb)));
   
   keys_.push_back(make_pair(std::string("MibS_useLocalSearchDepthUb"),
            AlpsParameter(AlpsIntPar, useLocalSearchDepthUb)));

   keys_.push_back(make_pair(std::string("MibS_useImprovingDirectionOracle"),
              AlpsParameter(AlpsIntPar, useImprovingDirectionOracle)));
   
   keys_.push_back(make_pair(std::string("MibS_useImprovingDirectionPool"),
              AlpsParameter(AlpsIntPar, useImprovingDirectionPool)));
   
   keys_.push_back(make_pair(std::string("MibS_maxImprovingDirectionPoolSize"),
              AlpsParameter(AlpsIntPar, maxImprovingDirectionPoolSize)));

   //solve lower-level Parameters
   keys_.push_back(make_pair(std::string("MibS_solveSecondLevelEveryIteration"),
			     AlpsParameter(AlpsIntPar, solveSecondLevelEveryIteration)));

   keys_.push_back(make_pair(std::string("MibS_solveSecondLevelEveryIterationRoot"),
			     AlpsParameter(AlpsIntPar,
                                           solveSecondLevelEveryIterationRoot)));

   keys_.push_back(make_pair(std::string("MibS_solveSecondLevelWhenXYVarsInt"),
			     AlpsParameter(AlpsIntPar, solveSecondLevelWhenXYVarsInt)));

   keys_.push_back(make_pair(std::string("MibS_solveSecondLevelWhenXVarsInt"),
			     AlpsParameter(AlpsIntPar, solveSecondLevelWhenXVarsInt)));

   keys_.push_back(make_pair(std::string("MibS_solveSecondLevelWhenYVarsInt"),
			     AlpsParameter(AlpsIntPar, solveSecondLevelWhenYVarsInt)));

   keys_.push_back(make_pair(std::string("MibS_solveSecondLevelWhenLVarsInt"),
			     AlpsParameter(AlpsIntPar, solveSecondLevelWhenLVarsInt)));

   keys_.push_back(make_pair(std::string("MibS_solveSecondLevelWhenLVarsFixed"),
			     AlpsParameter(AlpsIntPar, solveSecondLevelWhenLVarsFixed)));

   //solve problem UB
   keys_.push_back(make_pair(std::string("MibS_computeBestUBWhenXVarsInt"),
			     AlpsParameter(AlpsIntPar, computeBestUBWhenXVarsInt)));

   keys_.push_back(make_pair(std::string("MibS_computeBestUBWhenLVarsInt"),
			     AlpsParameter(AlpsIntPar, computeBestUBWhenLVarsInt)));

   keys_.push_back(make_pair(std::string("MibS_computeBestUBWhenLVarsFixed"),
			     AlpsParameter(AlpsIntPar, computeBestUBWhenLVarsFixed)));

   keys_.push_back(make_pair(std::string("MibS_useLinkingSolutionPool"),
			     AlpsParameter(AlpsIntPar, useLinkingSolutionPool)));

   keys_.push_back(make_pair(std::string("MibS_newPureIntCutDepthLb"),
			     AlpsParameter(AlpsIntPar, newPureIntCutDepthLb)));

   keys_.push_back(make_pair(std::string("MibS_newPureIntCutDepthUb"),
			     AlpsParameter(AlpsIntPar, newPureIntCutDepthUb)));

   keys_.push_back(make_pair(std::string("MibS_boundCutOptimalType"),
			     AlpsParameter(AlpsIntPar, boundCutOptimalType)));

   keys_.push_back(make_pair(std::string("MibS_boundCutDepthLb"),
			     AlpsParameter(AlpsIntPar, boundCutDepthLb)));

   keys_.push_back(make_pair(std::string("MibS_boundCutDepthUb"),
			     AlpsParameter(AlpsIntPar, boundCutDepthUb)));

   keys_.push_back(make_pair(std::string("MibS_boundCutFreq"),
			     AlpsParameter(AlpsIntPar, boundCutFreq)));

   keys_.push_back(make_pair(std::string("MibS_boundCutNodeLim"),
			     AlpsParameter(AlpsIntPar, boundCutNodeLim)));

   keys_.push_back(make_pair(std::string("MibS_relaxTypeParamBoundCut"),
   			     AlpsParameter(AlpsIntPar, relaxTypeParamBoundCut)));

   keys_.push_back(make_pair(std::string("MibS_maxCutDepth"),
   			     AlpsParameter(AlpsIntPar, maxCutDepth)));
   //--------------------------------------------------------
   // String Parameters.
   //--------------------------------------------------------
   
   keys_.push_back(make_pair(std::string("MibS_auxiliaryInfoFile"),
			     AlpsParameter(AlpsStringPar, auxiliaryInfoFile)));

   keys_.push_back(make_pair(std::string("MibS_feasCheckSolver"),
			     AlpsParameter(AlpsStringPar, feasCheckSolver)));

   keys_.push_back(make_pair(std::string("MibS_inputFormat"),
			     AlpsParameter(AlpsStringPar, inputFormat)));

   keys_.push_back(make_pair(std::string("MibS_writeInstanceFile"),
			     AlpsParameter(AlpsStringPar, writeInstanceFile)));

   keys_.push_back(make_pair(std::string("MibS_writeSolnFile"),
            AlpsParameter(AlpsStringPar, writeSolnFile)));

   //--------------------------------------------------------
   // Double Parameters.
   //--------------------------------------------------------

   keys_.push_back(make_pair(std::string("MibS_boundCutTimeLim"),
			     AlpsParameter(AlpsDoublePar, boundCutTimeLim)));

}

//#############################################################################

void 
MibSParams::setDefaultEntries() {
   
   //-------------------------------------------------------------
   // Bool Parameters.
   //-------------------------------------------------------------

   setEntry(useValFuncCut, false);
     
   setEntry(useBoundCut, false);
   
   setEntry(boundCutOptimal, true);
   
   setEntry(boundCutRelaxUpper, false);

   setEntry(useIpBound, false);

   setEntry(isBilevelBranchProb, false);

   setEntry(warmStartLL, false);

   setEntry(doDualFixing, false);

   setEntry(turnOffDefaultCuts, false);

   setEntry(printProblemInfo, true);

   setEntry(allowRemoveCut, false);

   setEntry(useNewPureIntCut, false);

   setEntry(printParameters, false);

   setEntry(solveInstance, true);

   //-------------------------------------------------------------
   // Int Parameters.
   //-------------------------------------------------------------
   
   //   setEntry(verbosity, 0);
   
   setEntry(whichActiveConMethod, SIMPLE);

   setEntry(maxNumActiveCons, BIGCONSTANT);

   setEntry(bilevelProblemType, GENERAL);

   setEntry(bilevelCutTypes, GENERALONLY);

   setEntry(miblpCutStrategy, BRANCHANDCUT);

   setEntry(objBoundStrategy, LPBOUND);

   setEntry(milpCutStrategy, MibSMILPCutStrategyNotSet);

   setEntry(blisBranchStrategy, 1);

   setEntry(branchStrategy, MibSBranchingStrategyNotSet);

   setEntry(upperFileFormat, 0);

   setEntry(maxThreadsLL, 1);

   setEntry(whichCutsLL, 2);

   setEntry(usePreprocessor, PARAM_NOTSET);

   setEntry(useLowerObjHeuristic, PARAM_OFF);

   setEntry(useObjCutHeuristic, PARAM_OFF);

   setEntry(useWSHeuristic, PARAM_OFF);

   setEntry(useGreedyHeuristic, PARAM_NOTSET);

   setEntry(useIntegerNoGoodCut, PARAM_NOTSET);

   setEntry(useNoGoodCut, PARAM_NOTSET);

   setEntry(useGeneralizedNoGoodCut, PARAM_NOTSET);

   setEntry(useBendersBinaryCut, PARAM_NOTSET);

   setEntry(useBendersInterdictionCut, PARAM_NOTSET);

   setEntry(bendersInterdictionCutType, MibSBendersInterdictionCutTypeJustOneCut);

   setEntry(useImprovingSolutionIC, PARAM_NOTSET);

   setEntry(ISICGenStrategy, MibSISICGenStrategyNotSet);
            
   setEntry(useImprovingDirectionIC, PARAM_NOTSET);

   setEntry(IDICGenStrategy, MibSIDICGenStrategyNotSet);
            
   setEntry(useHypercubeIC, PARAM_NOTSET);

   setEntry(useTenderIC, PARAM_NOTSET);

   setEntry(useHybridIC, PARAM_NOTSET);

   setEntry(bilevelFreeSetTypeISIC, MibSBilevelFreeSetTypeISICWithLLOptSol);

   // feb223

   setEntry(improvingDirectionType, MibSImprovingDirectionTypeNotSet);

   setEntry(maxNeighborhoodSize, PARAM_NOTSET);

   setEntry(maxFeasImprovingDirections, PARAM_NOTSET);

   setEntry(useLocalSearchDepthLb, -1);

   setEntry(useLocalSearchDepthUb, -1);

   //====================================================

   setEntry(solveSecondLevelEveryIteration, PARAM_NOTSET);

   setEntry(solveSecondLevelEveryIterationRoot, PARAM_OFF);

   setEntry(solveSecondLevelWhenXYVarsInt, PARAM_ON);

   setEntry(solveSecondLevelWhenXVarsInt, PARAM_OFF);

   setEntry(solveSecondLevelWhenYVarsInt, PARAM_OFF);

   setEntry(solveSecondLevelWhenLVarsInt, PARAM_OFF);

   setEntry(solveSecondLevelWhenLVarsFixed, PARAM_ON);

   setEntry(computeBestUBWhenXVarsInt, PARAM_OFF);

   setEntry(computeBestUBWhenLVarsInt, PARAM_OFF);

   setEntry(computeBestUBWhenLVarsFixed, PARAM_ON);

   setEntry(useLinkingSolutionPool, PARAM_ON);

   // feb223

   setEntry(useImprovingDirectionOracle, PARAM_OFF);

   setEntry(useImprovingDirectionPool, PARAM_NOTSET);

   setEntry(maxImprovingDirectionPoolSize, PARAM_NOTSET);

   //====================================================

   setEntry(newPureIntCutDepthLb, -1);

   setEntry(newPureIntCutDepthUb, -1);

   setEntry(boundCutOptimalType, MibSBoundCutOptimalTypeParametric);

   setEntry(boundCutDepthLb, -1);

   setEntry(boundCutDepthUb, -1);

   setEntry(boundCutFreq, 1);

   setEntry(boundCutNodeLim, ALPS_INT_MAX);

   setEntry(relaxTypeParamBoundCut, MibSRelaxTypeParamBoundCutLP);

   setEntry(maxCutDepth, ALPS_INT_MAX);

   //-------------------------------------------------------------
   // Double Parameters
   //-------------------------------------------------------------

   setEntry(boundCutTimeLim, 3600);
   
   //-------------------------------------------------------------
   // String Parameters
   //-------------------------------------------------------------
  
   setEntry(auxiliaryInfoFile, "");

   setEntry(feasCheckSolver, "SYMPHONY");

   setEntry(inputFormat, "indexBased");

   setEntry(writeInstanceFile, "PARAM_NOTSET");

   setEntry(writeSolnFile, "PARAM_NOTSET");
}

//#############################################################################
