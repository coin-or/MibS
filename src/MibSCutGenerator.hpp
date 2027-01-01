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

#ifndef MibsCutGenerator_h_
#define MibsCutGenerator_h_

#include "MibSModel.hpp"

#include <algorithm>
#include <vector>

//#############################################################################

/** The rays of the cone of the optimal basis of the LP relaxation that
    intersection cuts are computed from, one for each variable treated as
    nonbasic. The only nonzero entries of a ray are those of the basic
    structural variables and that of the variable the ray belongs to, so the
    rays are stored compactly. Dense arrays over all structural variables
    would need (number of rays) x (number of structural variables) doubles,
    which is far too much for problems with many variables. */

class MibSRays {

 private:

   /** Number of structural variables (the dimension of a ray) */
   int numStruct_;

   /** Indices of the basic structural variables */
   std::vector<int> support_;

   /** Entries of the rays for the basic structural variables: entry k of
       ray i, for variable support_[k], is values_[i * support_.size() + k] */
   std::vector<double> values_;

   /** The structural variable each ray belongs to (-1 if it belongs to a
       slack variable) and its entry in the ray */
   std::vector<int> ownIndex_;
   std::vector<double> ownValue_;

 public:

   MibSRays(int numStruct, int numRays, int numSupport, const int *support):
      numStruct_(numStruct),
      support_(support, support + numSupport),
      values_(static_cast<size_t>(numRays) * numSupport, 0.0),
      ownIndex_(numRays, -1),
      ownValue_(numRays, 0.0) {}

   int getNumStruct() const { return numStruct_; }

   int getNumSupport() const { return static_cast<int>(support_.size()); }

   /** Indices of the basic structural variables */
   const int *getSupport() const {
      return support_.empty() ? NULL : &support_[0];
   }

   /** Entries of ray i for the variables getSupport() */
   double *getSupportValues(int i) {
      return values_.empty() ? NULL : &values_[i * support_.size()];
   }
   const double *getSupportValues(int i) const {
      return values_.empty() ? NULL : &values_[i * support_.size()];
   }

   /** The structural variable ray i belongs to, or -1 */
   int getOwnIndex(int i) const { return ownIndex_[i]; }

   /** The entry of ray i for getOwnIndex(i) */
   double getOwnValue(int i) const { return ownValue_[i]; }

   void setOwn(int i, int index, double value) {
      ownIndex_[i] = index;
      ownValue_[i] = value;
   }

   /** Write ray i into ray, a dense array of size getNumStruct() */
   void toDense(int i, double *ray) const {
      std::fill(ray, ray + numStruct_, 0.0);
      const double *values = getSupportValues(i);
      for (size_t k = 0; k < support_.size(); k++){
	 ray[support_[k]] = values[k];
      }
      if (ownIndex_[i] >= 0){
	 ray[ownIndex_[i]] = ownValue_[i];
      }
   }
};

//#############################################################################

class MibSCutGenerator : public BlisConGenerator {

 private:

   MibSModel * localModel_;
   double upper_;
   int auxCount_;
   int maximalCutCount_;
   int numCalledBoundCut_;
   bool isBigMBendBinSet_;
   double bigMBendBin_;
   OsiSolverInterface * ImprovingDirectionICSolver_;
   std::vector<int> leafNodeCutTmpHist_; 

   // feb223
  //  LocalSearch structures
  /** Column ordered Matrix G2 **/
  CoinPackedMatrix *G2ColOrd_;
  /** Collection of feasible improving direction found during LocalSearch **/
  std::vector<IMPROVING_DIRECTION> feasImprDirs_;
    
 public:
   
   /** Default Constructor **/
   MibSCutGenerator(MibSModel *mibs=0);
   
   /** Destructor **/
   ~MibSCutGenerator();

   /****************************************************************/
   //  feb223
   /** Helper function for ImprovingDirectionIC **/
   bool findImprovingDirectionLocalSearch(double *uselessIneqs, double *improvingDir,
                                double *lpSol, bool &isTimeLimReached);

   /****************************************************************/
   bool generateConstraints(BcpsConstraintPool &conPool);

   int addCut(BcpsConstraintPool &conPool,
	      double cutlb, double cutub,
	      std::vector<int> & indexList, 
   	      std::vector<double> &elementList,
	      bool removable);
   
   void setLocalModel(MibSModel *mibs) { localModel_ = mibs; }
   
   /** Add a cut pi_1x + pi_2y <= pi_0 - 1**/
   int bilevelFeasCut1(BcpsConstraintPool &conPool);
   
   /** Add a a lift-and-project cut for bilevel infeasible solution **/
   int bilevelFeasCut2(BcpsConstraintPool &conPool);
   
   /** Add appropriate bilevel feasiblity cuts **/
   int feasibilityCuts(BcpsConstraintPool &conPool);

   /** Add specialized bilevel feasiblity cuts **/
   int interdictionCuts(BcpsConstraintPool &conPool);

   /** Add specialized bilevel feasiblity cuts **/
   int binaryCuts(BcpsConstraintPool &conPool);

   /** Add no-good cuts for binary upper-level variables **/
   int noGoodCut(BcpsConstraintPool &conPool);

   int generalizedNoGoodCut(BcpsConstraintPool &conPool);

   /** Add Benders-type cuts for interdiction problems **/
   int bendersInterdictionOneCut(BcpsConstraintPool &conPool,
				   double *lSolution);

   int bendersInterdictionMultipleCuts(BcpsConstraintPool &conPool);

   /** Add Benders-type cuts for zero sum problems **/
   int bendersZeroSumCuts(BcpsConstraintPool &conPool);

    /** Add intersection cuts for general problems (IC: discrete, hypercube, tender: general) **/
    int intersectionCuts(BcpsConstraintPool &conPool,
			 double *optLowerSolution, MibSIntersectionCutType ICType);
    /** Helper function for IC*/
    bool findLowerLevelSolImprovingSolutionIC(double *uselessIneqs,
                                              double *lowerLevelSol,
                                              const double *sol);

    /** Helper function for IC*/
    bool getAlphaIC(const MibSRays &extRay, double *uselessIneqs, double* lowerSolution, int numStruct,
		    int numNonBasic, const double* lpSol, std::vector<double> &alphaVec);

    /** Helper function for IC*/
    double solveModelIC(double *uselessIneqs, double *ray, double *rhs, int numNonBasic);

    /** Helper function for ImprovingDirectionIC **/
    bool findLowerLevelSolImprovingDirectionIC(double *uselessIneqs,
                                               double *lowerLevelSol,
                                               double* lpSol,
                                               double k = 0);

    /** Helper function for ImprovingDirectionIC. rowTimesRays holds the
        products of the follower's rows and bounds with the rays. Missing ones
        are added, so that several directions at one point can share them.
        Pass an empty vector at a new point **/
    bool getAlphaImprovingDirectionIC(const MibSRays &extRay, double *uselessIneqs,
                                      double* lowerSolution,
                                      int numStruct, int numNonBasic, double* lpSol,
                                      std::vector<double> &alphaVec,
                                      std::vector<std::vector<double> > &rowTimesRays);

    /** Number of rays that the bilevel free set blocks, and depth of the cut:
        its distance from the LP solution in the space of the nonbasic
        variables, with the coefficients as they are in the final cut **/
    void measureCut(const MibSRays &extRay, const int *isBasic,
                    const std::vector<double> &alpha,
                    int &numBlocked, double &depth) const;

    /** Choose the direction in feasImprDirs_ whose bilevel free set blocks the
        fewest rays, with ties broken by the depth of the cut and then by the
        order in feasImprDirs_, and compute the step length alpha along each
        ray. uselessIneqs and improvingDir hold the first direction on entry
        and the chosen one on return. Return false if no ray is blocked **/
    bool chooseImprovingDirection(const MibSRays &extRay, const int *isBasic,
                                  double *uselessIneqs, double *improvingDir,
                                  int numStruct, int numNonBasic, double *lpSol,
                                  std::vector<double> &alpha,
                                  std::vector<std::vector<double> > &rowTimesRays);

    /** Collect in feasImprDirs_ the directions of the pool
        (seenImprovingDirections) that are feasible at lpSol. Return whether
        there is one. If not, a direction may still exist **/
    bool findImprovingDirectionInPool(double *uselessIneqs, double *improvingDir,
                                      const double *lpSol);

    /** Raise the score of the direction that gave a cut, adding it to the pool
        if it is new, and lower all others **/
    void updateImprovingDirectionPool(const double *improvingDir);

    /** Helper function for hypercube IC*/
    void storeBestSolHypercubeIC(const double* lpSol, double optLowerObj,
                                 bool &isTimeLimReached);

    /** Helper function for hypercube IC*/
    void getAlphaHypercubeIC(const MibSRays &extRay, int numStruct, int numNonBasic,
			     std::vector<double> &alphaVec);

    /** Helper function for Tender IC*/
    void storeBestSolTenderIC(const double* lpSol,
			      double optLowerObj);

    /** Helper function for Tender IC*/
    void getAlphaTenderIC(const MibSRays &extRay, int numNonBasic,
			  std::vector<double> &alphaVec);
		     
   /** Add bound cuts for general problems **/
   int boundCuts(BcpsConstraintPool &conPool, double *passedObjCoeff, double &passedRhs,
		 bool &isInfeasible);

   /** Getting the bounds and constraints of the leaf nodes (for parametric bound cut) **/
   void getConstBoundLeafNodes(AlpsTreeNode *node);

   /** Find the rhs of bound cut by using the leaf nodes of bunding problem **/
   double getRhsParamBoundCut(bool *isTimeLimReached);

   /** Find the leaf nodes of bounding problem **/
    void findLeafNodes(AlpsTreeNode *node, int *numStoredCuts,
		       int *numLeafNodes,
		       std::vector<int> &cutStarts,
		       std::vector<int> &cutIndices,
		       std::vector<double> &cutValues,
		       std::vector<double> &cutBounds,
		       std::vector<int> &sourceNode,
		       std::vector<int> &leafNodeCutInf,
		       std::vector<int> &leafNodeCutStatrs,
		       std::vector<double> &leafNodeLBs,
		       std::vector<double> &leafNodeUBs);

   /** Solve the leaf nodes of bounding problem **/
  double solveLeafNode(int leafNodeIndex, bool *isTimeLimReached);

   /** Getting the constraints at each leaf node **/
  CoinPackedMatrix * getLeafConst(int nodeIndex, int &numRows,
				  std::vector<double> &rowLb, std::vector<double> &rowUb);

   /** Setting up MIP solver and solving it **/
   void solveMips(OsiSolverInterface * mipSolver);
  
   /** Add disjunctive cuts for binary upper-level variables **/
   int bendersBinaryCut(BcpsConstraintPool &conPool);

   /** Add disjunctive cuts for binary upper-level variables (current sol)**/
   int bendersBinaryCutCurrent(BcpsConstraintPool &conPool);

   /** Add disjunctive cuts for binary upper-level variables (maximal sol) **/
   int bendersBinaryCutMaximal(BcpsConstraintPool &conPool);

   /** Solve the big M problem for Benders binary cut **/
   bool findBigMBendersBinaryCut(double &bigM);

   /** Add disjunctive cuts for binary upper-level variables (current sol)**/
   int weakBendersBinaryCutCurrent(BcpsConstraintPool &conPool);

   /** Add disjunctive cuts for binary upper-level variables (maximal sol) **/
   int weakBendersBinaryCutMaximal(BcpsConstraintPool &conPool);

   /** Use the cut generator LP to find the deepest L and P cut **/
   double * findDeepestLandPCut_ValFunc();

   /** Use the cut generator LP to find the deepest L and P cut **/
   double * findDeepestLandPCut_IncObj(double * uppersol, 
				       double * lowersol,
				       double * optlowersol);
   
   /** Find the maximal UL binary solution over current constraint region **/
   const double * findMaximalUpperSol(OsiSolverInterface * si);

   /** old function, delete eventually **/
   double * findDeepestLandPCut1();//stable (but maybe wrong)

   /** Store the matrices A2, G2 and lower-level coeffs (all constraints are 'L') **/
   void getLowerMatrices(bool getLowerConstCoefMatrix, bool getA2Matrix, bool getG2Matrix);
   
 private:

   /** Set the upper bound for the current cut **/
   inline void setCutUpperBound(double val) {upper_ = val;}
   
   /** Get the upper bound for the current cut **/
   double getCutUpperBound() {return upper_;}
   
   /** Get the binding constraints at the current solution **/
   int * getBindingCons();

   /** Get all the binding constraints **/
   int * getBindingConsSimple();

   /** Get the binding constraints using basis information **/
   int * getBindingConsBasis();

};

#endif
