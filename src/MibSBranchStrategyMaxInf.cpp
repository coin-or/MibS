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

#include "MibSBranchStrategyMaxInf.hpp"
#include "MibSModel.hpp"
#include "MibSObjectInt.hpp"

//#include "BlisObjectInt.h"
//#include "BlisModel.h"

//#############################################################################
MibSBranchStrategyMaxInf::MibSBranchStrategyMaxInf()
   : BlisBranchStrategyMaxInf()
{


}

//#############################################################################
MibSBranchStrategyMaxInf::MibSBranchStrategyMaxInf(BlisModel *model)
   : BlisBranchStrategyMaxInf(model)
{

}

//#############################################################################
MibSBranchStrategyMaxInf::~MibSBranchStrategyMaxInf()
{

}

//#############################################################################

/** Create a set of candidate branching objects. */
int 
MibSBranchStrategyMaxInf::createCandBranchObjects(int numPassesLeft, double ub)
{
    BlisModel *model = dynamic_cast<BlisModel *>(model_);
    MibSModel *mibsmodel = dynamic_cast<MibSModel *>(model);
    OsiSolverInterface *solver = model->solver();

    int i, index(0);
    int numCols = model->getNumCols();
    const double *solution = solver->getColSolution();
    double *objCoef = model->getObjCoef();
    char *colType = mibsmodel->colType_;

    // The variables MibS_branchStrategy allows branching on
    bool *candidate = new bool[numCols];
    if (!mibsmodel->findBranchingCandidates(solution, candidate)){
       // See MibSBranchStrategyPseudo::createCandBranchObjects()
       delete [] candidate;
       throw CoinError("No variable to branch on at an unpruned node",
                       "createCandBranchObjects",
                       "MibSBranchStrategyMaxInf");
    }

    // As in BlisBranchStrategyMaxInf, the candidate with the largest
    // |objective coefficient| times infeasibility, or else the most
    // infeasible one. If no candidate is fractional (linking variables
    // that are not fixed, at integral values), the one with the largest
    // |objective coefficient|.
    BlisObjectInt *intObject = NULL;
    BlisObjectInt *maxInfObject = NULL, *maxScoreObject = NULL;
    BlisObjectInt *maxCoefObject = NULL;
    int preferDir(-1), maxInfDir(-1), maxScoreDir(-1), maxCoefDir(-1);
    double infeasibility, score;
    double maxInf(0.0), maxScore(0.0), maxCoef(-1.0);

    for (i = 0; i < numCols; ++i) {
       if (colType[i] == 'C'){
          continue;
       }
       if (candidate[i]){
          // model->objects() has the integer variables in column order
          intObject = dynamic_cast<BlisObjectInt *>(model->objects(index));
          assert(intObject->columnIndex() == i);
          infeasibility = intObject->infeasibility(model, preferDir);
          score = ALPS_FABS(objCoef[i] * infeasibility);
          if (infeasibility > maxInf){
             maxInfObject = intObject;
             maxInfDir = preferDir;
             maxInf = infeasibility;
          }
          if (score > maxScore){
             maxScoreObject = intObject;
             maxScoreDir = preferDir;
             maxScore = score;
          }
          if (ALPS_FABS(objCoef[i]) > maxCoef){
             maxCoefObject = intObject;
             maxCoefDir = preferDir;
             maxCoef = ALPS_FABS(objCoef[i]);
          }
       }
       index++;
    }
    delete [] candidate;

    if (maxScoreObject){
       maxInfObject = maxScoreObject;
       maxInfDir = maxScoreDir;
    }else if (!maxInfObject){
       maxInfObject = maxCoefObject;
       maxInfDir = maxCoefDir;
    }

    numBranchObjects_ = 1;
    branchObjects_ = new BcpsBranchObject* [1];
    branchObjects_[0] = maxInfObject->createBranchObject(model, maxInfDir);
    
    return 0;
}
