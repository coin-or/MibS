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

#ifndef MibSConstants_h_
#define MibSConstants_h_

#define BIGCONSTANT 10000

/*---------  status of variables  --------------------------------*/
#define VAR_BASIC 1
#define VAR_FREE  2
#define VAR_AT_LB 3
#define VAR_AT_UB 4

#define PARAM_NOTSET  -1
#define PARAM_OFF      0
#define PARAM_ON       1

/*---------  limits for intersection cuts  -----------------------*/
/* An intersection cut is discarded if the largest absolute value of its   */
/* coefficients exceeds the smallest by more than this factor, or if the   */
/* current solution violates it by less than this fraction of the largest. */
#define MIBS_IC_MAX_DYNAMISM      1.0e9
#define MIBS_IC_MIN_REL_VIOLATION 1.0e-9

//#############################################################################

enum MibSVarType{
    MibSVarUpper,
    MibSVarLinking,
    MibSVarLower,
};

//#############################################################################

enum MibSSolType{
    MibSNoSol = -1,
    MibSRelaxationSol,
    MibSHeurSol
};

//#############################################################################

enum MibSMILPCutStrategy{
   MibSMILPCutStrategyNotSet = -2,
   MibSMILPCutStrategyDefault,         //blisCutStrategyNotSet 
   MibSMILPCutStrategyNone,             //blisCutStrategyNone
   MibSMILPCutStrategyRoot,            //blisCutStrategyRoot
   MibSMILPCutStrategyAuto,            //blisCutStrategyAuto 
   MibSMILPCutStrategyPeriodic         //blisCutStrategyPeriodic
};

//#############################################################################

enum MibSBranchingStrategy{
    MibSBranchingStrategyNotSet = -1,
    MibSBranchingStrategyFractional,
    MibSBranchingStrategyLinking,
    MibSBranchingStrategyLower
};
 
//#############################################################################

enum MibSLPSolStatus{
    MibSLPSolStatusUnknown = -1,
    MibSLPSolStatusInfeasible,
    MibSLPSolStatusFeasible
};

//#############################################################################

enum MibSLinkingPoolTag{
    MibSLinkingPoolTagIsNotSet = -4,
    MibSLinkingPoolTagLowerIsInfeasible,
    MibSLinkingPoolTagLowerIsFeasible,
    MibSLinkingPoolTagUBIsSolved
};

//#############################################################################

enum MibSBendersInterdictionCutType{
    MibSBendersInterdictionCutTypeJustOneCut = 0,
    MibSBendersInterdictionCutTypeMultipleCuts
};

//#############################################################################

enum MibSIntersectionCutType{
    MibSIntersectionCutTypeNotSet = 0,
    MibSIntersectionCutImprovingSolution,
    MibSIntersectionCutImprovingDirection,
    MibSIntersectionCutHypercube,
    MibSIntersectionCutTender,
    MibSIntersectionCutHybrid
};

//#############################################################################

enum MibSBilevelFreeSetTypeISIC{
    MibSBilevelFreeSetTypeISICNotSet = -1,
    MibSBilevelFreeSetTypeISICWithLLOptSol,
    MibSBilevelFreeSetTypeISICWithNewLLSol
};

// feb223
//#############################################################################

enum MibSImprovingDirectionType{
    MibSImprovingDirectionTypeNotSet = -1,
    MibSImprovingDirectionTypeOptSol,
    MibSImprovingDirectionTypeLocalSearch
};

//#############################################################################

enum MibSIDICGenStrategy{
    MibSIDICGenStrategyNotSet = -1,
    MibSIDICGenStrategyAlways,
    MibSIDICGenStrategyAlwaysRoot,
    MibSIDICGenStrategyXYInt,
    MibSIDICGenStrategyLInt,
    MibSIDICGenStrategyYInt,
    MibSIDICGenStrategyYLInt
};

//#############################################################################

enum MibSISICGenStrategy{
    MibSISICGenStrategyNotSet = -1,
    MibSISICGenStrategyAlways,
    MibSISICGenStrategyAlwaysRoot,
    MibSISICGenStrategyXYInt,
    MibSISICGenStrategyLInt,
    MibSISICGenStrategyYInt,
    MibSISICGenStrategyYLInt,
};

//#############################################################################

enum MibSRelaxTypeParamBoundCut{
  MibSRelaxTypeParamBoundCutLP = 0,
  MibSRelaxTypeParamBoundCutMIP
};

//#############################################################################

enum MibSBoundCutOptimalType{
  MibSBoundCutOptimalTypeParametric = 0,
  MibSBoundCutOptimalTypeNonParametric
};

//############################################################################# 
/*---------  which_active_con_method choices --------------------------------*/
#define SIMPLE  0
#define BASIS  1

/*---------  bilevel_problem_type choices --------------------------------*/
#define GENERAL  0
#define INTERDICT  1

/*---------  bilevel_cut_typeschoices --------------------------------*/
#define GENERALONLY  0
#define GENERALINTERDICT  1
#define GENERALBINARYUL  2

/*---------  cut_strategy choices ----------------------------------------*/
#define BRANCHONLY 0
#define CUTONLY 1
#define BRANCHANDCUT 2

/*---------  obj_bound_strategy choices -------------------------------------*/
#define LPBOUND 0
#define KNAPBOUND 1

#endif
