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

#include "CoinPackedVector.hpp"
#include "OsiCbcSolverInterface.hpp"

#include "MibSBilevel.hpp"
#include "MibSModel.hpp"
#include "MibSTreeNode.hpp"
#include "MibSSolution.hpp"
#include "MibSHeuristic.hpp"
#include "MibSConfig.hpp"

#ifdef COIN_HAS_SYMPHONY
#include "symphony.h"
#include "SymConfig.h"
#include "OsiSymSolverInterface.hpp"
#endif
#ifdef COIN_HAS_CPLEX
#include "cplex.h"
#include "OsiCpxSolverInterface.hpp"
#endif

//#############################################################################
MibSSolType
MibSBilevel::createBilevel(CoinPackedVector* sol, 
			   MibSModel *mibs)
{
  
  /** Splits sol into two parts, upper- and lower-level components **/

  if(!mibs) return MibSNoSol;
  
  model_ = mibs;

  heuristic_ = new MibSHeuristic(mibs);

  int i(0);
  int N(model_->numVars_);
  int lN(model_->lowerDim_); // lower-level dimension
  int uN(model_->upperDim_); // upper-level dimension
  double etol(model_->BlisPar()->entry(BlisParams::integerTol));
  
  MibSBranchingStrategy branchPar = static_cast<MibSBranchingStrategy>
      (model_->MibSPar_->entry(MibSParams::branchStrategy));

  bool solveSecondLevelEveryIteration(model_->MibSPar_->entry
       (MibSParams::solveSecondLevelEveryIteration) == PARAM_ON);
  bool solveSecondLevelEveryIterationRoot(model_->MibSPar_->entry
       (MibSParams::solveSecondLevelEveryIterationRoot) == PARAM_ON);
  bool solveSecondLevelWhenXYVarsInt(model_->MibSPar_->entry
       (MibSParams::solveSecondLevelWhenXYVarsInt) == PARAM_ON);
  bool solveSecondLevelWhenXVarsInt(model_->MibSPar_->entry
       (MibSParams::solveSecondLevelWhenXVarsInt) == PARAM_ON);
  bool solveSecondLevelWhenYVarsInt(model_->MibSPar_->entry
       (MibSParams::solveSecondLevelWhenYVarsInt) == PARAM_ON);
  bool solveSecondLevelWhenLVarsInt(model_->MibSPar_->entry
       (MibSParams::solveSecondLevelWhenLVarsInt) == PARAM_ON);
  bool solveSecondLevelWhenLVarsFixed(model_->MibSPar_->entry
       (MibSParams::solveSecondLevelWhenLVarsFixed) == PARAM_ON);
  int cutStrategy(model_->MibSPar_->entry
		  (MibSParams::miblpCutStrategy));

  MibSSolType storeSol(MibSNoSol);
  
  assert(N == model_->solver()->getNumCols());

  model_->setNumRows(model_->solver()->getNumRows());
  model_->setUpperRowNum(model_->solver()->getNumRows() - model_->getLowerRowNum());
  model_->setUpperRowData();
  
  int *indices = sol->getIndices();
  double *values = sol->getElements();
  int numElements(sol->getNumElements()); // number of nonzero elements
  int * varType = model_->varType_; 
 
  if(!upperSolutionOrd_){
      upperSolutionOrd_ = new double[uN];
  }
  if(!lowerSolutionOrd_){
      lowerSolutionOrd_ = new double[lN];
  }
  if(!optUpperSolutionOrd_){
      optUpperSolutionOrd_ = new double[uN];
  }
  if(!optLowerSolutionOrd_){
      optLowerSolutionOrd_ = new double[lN];
  }
  
  CoinZeroN(upperSolutionOrd_, uN);
  CoinZeroN(lowerSolutionOrd_, lN);
  CoinZeroN(optUpperSolutionOrd_, uN);
  CoinZeroN(optLowerSolutionOrd_, lN);
  
  isIntegral_ = true;
  isUpperIntegral_ = true;
  isLowerIntegral_ = true;
  isLinkVarsIntegral_ = true;
  LPSolStatus_ = MibSLPSolStatusUnknown;
  isLinkVarsFixed_ = true;
  shouldPrune_ = false;
  isLowerSolved_ = false;
  isUBSolved_ = false;
  isContainedInLinkingPool_ = false;
  useBilevelBranching_ = true;
  isProvenOptimal_ = true;
  tagInSeenLinkingPool_ = MibSLinkingPoolTagIsNotSet;

  model_->countIteration_ ++;
  /*std::cout << "countIteration = " << model_->countIteration_ << std::endl;
  if(model_->countIteration_ == 821){
      std::cout << "Stop here!" << std::endl;
      }*/
  
  int * lowerColInd = mibs->getLowerColInd();
  int * upperColInd = mibs->getUpperColInd();
  int index(0);

  const double *lower = model_->solver()->getColLower();
  const double *upper = model_->solver()->getColUpper();
  double value;
  for(i = 0; i < numElements; i ++){
    index = indices[i];
    value = CoinMax(values[i], lower[index]);
    value = CoinMin(value, upper[index]);
    if(binarySearch(0, uN - 1, index, upperColInd) >= 0){
       if(fabs(floor(value + 0.5) - value) > etol){
#if 1
	   if(varType[index] == MibSVarLinking){
	       isLinkVarsIntegral_ = false;
	   }
	   if(mibs->solver()->isInteger(index)){
	       isUpperIntegral_ = false;
	       isIntegral_ = false;
	       LPSolStatus_ = MibSLPSolStatusInfeasible;
	   }
#endif
       }  
    }
    else{
       if(fabs(floor(value + 0.5) - value) > etol){
#if 1
	  //This check is failing when Blis has already declared the solution integral
	  //It's not really needed
	  if(mibs->solver()->isInteger(index)){
             isLowerIntegral_ = false;
             isIntegral_ = false;
	     LPSolStatus_ = MibSLPSolStatusInfeasible;
	  }
#endif
       }    
    }
  }

  for(i = 0; i < uN; i++){
    index = upperColInd[i];
    if((varType[index] == MibSVarLinking) &&
      (fabs(upper[index] - lower[index]) > etol)){
        isLinkVarsFixed_ = false;
        break;
    }  
  }
  
  /* put the solution in order by integers first */

  int pos(0);

  for (i = 0; i < numElements; i++){
      index = indices[i];
      pos = binarySearch(0, lN - 1, index, lowerColInd);
      if (pos < 0){
	  pos = binarySearch(0, uN - 1, index, upperColInd);
	  if ((mibs->solver()->isInteger(index)) &&
	      (((values[i] - floor(values[i])) < etol) ||
	       ((ceil(values[i]) - values[i]) < etol))){
	      upperSolutionOrd_[pos] = (double) floor(values[i] + 0.5);
	  }else{
	      upperSolutionOrd_[pos] = values[i];
	  }
	  optUpperSolutionOrd_[pos] = upperSolutionOrd_[pos];
      }else{
	  if ((mibs->solver()->isInteger(index)) &&
	      (((values[i] - floor(values[i])) < etol) ||
	       ((ceil(values[i]) - values[i]) < etol))){
	      lowerSolutionOrd_[pos] = (double) floor(values[i] + 0.5);
	  }else{
	      lowerSolutionOrd_[pos] = values[i];
	  }
	  optLowerSolutionOrd_[pos] = lowerSolutionOrd_[pos];	
      }
  }

  int solType(0);
  
  if(isLinkVarsIntegral_){
      std::vector<double> linkSol;
      for(i = 0; i < uN; i++){
	  index = upperColInd[i];
	  if(varType[index] == MibSVarLinking){
	      linkSol.push_back(upperSolutionOrd_[i]);
	  }
      }
      if(model_->seenLinkingSolutions.find(linkSol) !=
	 model_->seenLinkingSolutions.end()){
	  isContainedInLinkingPool_ = true;
	  solType = model_->seenLinkingSolutions.find(linkSol)->second.tag;
      }
  }
	 
  if(isContainedInLinkingPool_){
      tagInSeenLinkingPool_ = static_cast<MibSLinkingPoolTag>(solType);
  }
  if(tagInSeenLinkingPool_ == MibSLinkingPoolTagLowerIsInfeasible){
      LPSolStatus_ = MibSLPSolStatusInfeasible;
  }

  //steps 5-6
  if((isLinkVarsFixed_) && ((tagInSeenLinkingPool_ ==
			     MibSLinkingPoolTagLowerIsInfeasible) ||
			 (tagInSeenLinkingPool_ == MibSLinkingPoolTagUBIsSolved))){
      useBilevelBranching_ = false;
      shouldPrune_ = true;
  }

  //step 7
  if(!shouldPrune_ && 
  	 !(model_->MibSPar_->entry(MibSParams::useImprovingDirectionOracle))){
     if((tagInSeenLinkingPool_ == MibSLinkingPoolTagLowerIsFeasible ||
          tagInSeenLinkingPool_ == MibSLinkingPoolTagUBIsSolved) ||
         (!isContainedInLinkingPool_ &&
	  ((branchPar == MibSBranchingStrategyLinking && isIntegral_ &&
            isLinkVarsFixed_) ||
	   (branchPar != MibSBranchingStrategyLinking && isIntegral_) ||
	   (solveSecondLevelEveryIteration) ||
	   (solveSecondLevelEveryIterationRoot &&
            model_->activeNode_->getDepth() == 0) ||
	   (solveSecondLevelWhenXYVarsInt && isIntegral_) ||
	   (solveSecondLevelWhenXVarsInt && isUpperIntegral_) ||
	   (solveSecondLevelWhenYVarsInt && isLowerIntegral_) ||
	   (solveSecondLevelWhenLVarsInt && isLinkVarsIntegral_) ||
	   (solveSecondLevelWhenLVarsFixed && isLinkVarsFixed_ )))){
           storeSol = checkBilevelFeasibility(mibs->isRoot_);
      }
  }
  
  if(cutStrategy == 1){
      useBilevelBranching_ = false;
  }
  
  heuristic_->findHeuristicSolutions();

  delete heuristic_;

  return storeSol;
}


//#############################################################################
MibSSolType
MibSBilevel::checkBilevelFeasibility(bool isRoot)
{
    bool warmStartLL(model_->MibSPar_->entry
		     (MibSParams::warmStartLL));
    int maxThreadsLL(model_->MibSPar_->entry
		     (MibSParams::maxThreadsLL));
    int whichCutsLL(model_->MibSPar_->entry
		    (MibSParams::whichCutsLL));
    std::string feasCheckSolver(model_->MibSPar_->entry
				(MibSParams::feasCheckSolver));
    int computeBestUBWhenXVarsInt(model_->MibSPar_->entry
			      (MibSParams::computeBestUBWhenXVarsInt));
    int computeBestUBWhenLVarsInt(model_->MibSPar_->entry
				     (MibSParams::computeBestUBWhenLVarsInt));
    int computeBestUBWhenLVarsFixed(model_->MibSPar_->entry
				    (MibSParams::computeBestUBWhenLVarsFixed));
    int useLinkingSolutionPool(model_->MibSPar_->entry
			    (MibSParams::useLinkingSolutionPool));
    double timeLimit(model_->AlpsPar()->entry(AlpsParams::timeLimit));
    double remainingTime(0.0), startTimeVF(0.0), startTimeUB(0.0);
    MibSSolType storeSol(MibSNoSol);
    int lN(model_->lowerDim_); // lower-level dimension
    int uN(model_->upperDim_); // upper-level dimension
    int i(0), index(0), pos(0);
    double etol(model_->etol_), objVal(0.0), lowerObj(0.0);
    int * varType = model_->varType_;
    int * lowerColInd = model_->getLowerColInd();
    int * upperColInd = model_->getUpperColInd();
    double *lowerSol = new double[lN];
    CoinFillN(lowerSol, lN, 0.0);

    std::vector<double> shouldStoreValuesLowerSol(lN);
    std::vector<double> shouldStoreValuesUBSol(lN + uN);

    const double * sol = model_->solver()->getColSolution();
    
    std::vector<double> linkSol;
    for(i = 0; i < uN; i++){
	index = upperColInd[i];
	if(varType[index] == MibSVarLinking){
	    linkSol.push_back(upperSolutionOrd_[i]);
	}
    }

    isProvenOptimal_ = true; 

    if(!isContainedInLinkingPool_){
	
	//isProvenOptimal_ = true;
    
	/*if (warmStartLL && (feasCheckSolver == "SYMPHONY") && solver_){
	    solver_ = setUpModel(model_->getSolver(), false);
	}else{
	    //if (solver_){
	//	delete solver_;
	   // }
	    solver_ = setUpModel(model_->getSolver(), true);
	}*/

	if(lSolver_){
	    lSolver_ = setUpModel(model_->getSolver(), false);
	}
	else{
	    lSolver_ = setUpModel(model_->getSolver(), true);
	}
	    
	OsiSolverInterface *lSolver = lSolver_;

	remainingTime = timeLimit - model_->broker_->subTreeTimer().getTime();
	if(remainingTime <= etol){
	    // YX: replace shouldPrune_ by timeout
	    model_->setTimeLimitReached();
	    storeSol = MibSNoSol;
	    goto TERM_CHECKBILEVELFEAS;
	}
	
	remainingTime = CoinMax(remainingTime, 0.00);
	
	if (feasCheckSolver == "Cbc"){
	    dynamic_cast<OsiCbcSolverInterface *> 
		(lSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
	}else if (feasCheckSolver == "SYMPHONY"){
#if COIN_HAS_SYMPHONY
	    //dynamic_cast<OsiSymSolverInterface *> 
	    // (lSolver)->setSymParam("prep_level", -1);
	    
	    sym_environment *env = dynamic_cast<OsiSymSolverInterface *> 
		(lSolver)->getSymphonyEnvironment();
	    
	    if (warmStartLL){
               sym_set_int_param(env, "keep_warm_start", TRUE);
               sym_set_int_param(env, "should_use_rel_br", FALSE);
               sym_set_int_param(env, "should_warmstart_node", TRUE);
               sym_set_int_param(env, "sensitivity_analysis", TRUE);
               sym_set_int_param(env, "sensitivity_bounds", TRUE);
               sym_set_int_param(env, "set_obj_upper_lim", FALSE);
	    }
            sym_set_int_param(env, "use_hot_starts", FALSE);
	    sym_set_dbl_param(env, "time_limit", remainingTime);
	    sym_set_int_param(env, "do_primal_heuristic", FALSE);
	    sym_set_int_param(env, "verbosity", -2);
	    sym_set_int_param(env, "prep_level", -1);
	    sym_set_int_param(env, "max_active_nodes", maxThreadsLL);
	    sym_set_int_param(env, "tighten_root_bounds", FALSE);
	    sym_set_int_param(env, "max_sp_size", 100);
	    sym_set_int_param(env, "do_reduced_cost_fixing", FALSE);
	    // SYMPHONY cannot warm start after a change of the right-hand
	    // side when cuts were generated, and the right-hand side of the
	    // lower-level problem changes with every upper-level solution.
	    // Before coin-or/SYMPHONY#359, resolve() then returned without
	    // solving and still reported the status of the previous solve.
	    if (whichCutsLL == 0 || warmStartLL){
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
	    lSolver->setHintParam(OsiDoReducePrint);
	    lSolver->messageHandler()->setLogLevel(0);
	    CPXENVptr cpxEnv = 
		dynamic_cast<OsiCpxSolverInterface*>(lSolver)->getEnvironmentPtr();
	    assert(cpxEnv);
	    CPXsetintparam(cpxEnv, CPX_PARAM_SCRIND, CPX_OFF);
	    CPXsetintparam(cpxEnv, CPX_PARAM_THREADS, maxThreadsLL);
#endif
	}
	
	//step 8
	if (warmStartLL && feasCheckSolver == "SYMPHONY"){
#if 0
            // Uncomment to debug warm-starting
            sym_environment *env = dynamic_cast<OsiSymSolverInterface *> 
               (lSolver)->getSymphonyEnvironment();
            sym_write_warm_start_desc(sym_get_warm_start(env, TRUE), "ws.txt");
	    lSolver->resolve();
            if (lSolver->isProvenOptimal()){
               double objVal1 = lSolver->getObjValue() * model_->getLowerObjSense();
               lSolver->branchAndBound();
               double objVal2 = lSolver->getObjValue() * model_->getLowerObjSense();
               assert (objVal1 == objVal2);
            }
#else
	    lSolver->resolve();
#endif       
	    setWarmStart(lSolver->getWarmStart());
	}else{
	  startTimeVF = model_->broker_->subTreeTimer().getTime();
	  lSolver->branchAndBound();
          //lSolver->writeLp("water");
	  model_->timerVF_ += model_->broker_->subTreeTimer().getTime() - startTimeVF;
	}
  
	model_->counterVF_ ++;
	isLowerSolved_ = true;
	
	if((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
					       (dynamic_cast<OsiSymSolverInterface *>
						(lSolver)->getSymphonyEnvironment()))){
	    // YX: replace shouldPrune_ by timeout
	    model_->setTimeLimitReached();
	    storeSol = MibSNoSol;
	    goto TERM_CHECKBILEVELFEAS;
	}
	else if(!lSolver->isProvenOptimal()){
	    LPSolStatus_ = MibSLPSolStatusInfeasible;
	    isProvenOptimal_ = false;
	    if(useLinkingSolutionPool && isLinkVarsIntegral_){
	    //step 10
	    //Adding x_L to set E
		addSolutionToSeenLinkingSolutionPool
		    (MibSLinkingPoolTagLowerIsInfeasible, shouldStoreValuesLowerSol, 0.0);
	    }
	    if(isLinkVarsFixed_){
	      useBilevelBranching_ = false;
	      shouldPrune_ = true;
	    }
	}
	else{
	    //const double * sol = model_->solver()->getColSolution();
	    objVal = lSolver->getObjValue() * model_->getLowerObjSense();

	    objVal_ = objVal;

	    const double * values = lSolver->getColSolution();
	    
        // YX: round lSolver solution; sol (Relaxation soln) is not rounded?
        for (i = 0; i < lN; i++){			 
            if ((lSolver->isInteger(i)) &&
                (((values[i] - floor(values[i])) < etol) ||
                ((ceil(values[i]) - values[i]) < etol))){
                lowerSol[i] = (double) floor(values[i] + 0.5);
            }else{
                lowerSol[i] = (double) values[i];
            }
        }

	    if(useLinkingSolutionPool && isLinkVarsIntegral_){
		std::copy(lowerSol, lowerSol + lN, shouldStoreValuesLowerSol.begin());
		
		//step 12
		//Adding x_L to set E  
		addSolutionToSeenLinkingSolutionPool
		    (MibSLinkingPoolTagLowerIsFeasible, shouldStoreValuesLowerSol, objVal_);
		shouldStoreValuesLowerSol.clear();
	    }
	    
	    MibSTreeNode * node = static_cast<MibSTreeNode *>(model_->activeNode_);
	    MibSTreeNode * parent =
		static_cast<MibSTreeNode *>(model_->activeNode_->getParent());
	    
	    if((!node->isBoundSet())
	       && (node->getIndex() != 0)){
		double parentBound = parent->getLowerUB();
		node->setLowerUB(parentBound);
		node->setIsBoundSet(true);
	    }
	    
	    if(objVal > node->getLowerUB()){
		node->setLowerUB(objVal);
		node->setIsBoundSet(true);
	    }
	}
	/*if (!warmStartLL){
	    delete solver_;
	}*/
    }

    //step 13
    if(((!useLinkingSolutionPool || !isLinkVarsIntegral_) && (isProvenOptimal_)) ||
       ((tagInSeenLinkingPool_ == MibSLinkingPoolTagLowerIsFeasible) ||
	(tagInSeenLinkingPool_ == MibSLinkingPoolTagUBIsSolved))){

	if(useLinkingSolutionPool && isLinkVarsIntegral_){
	    //get optimal value  of (VF) from solution pool
	    //model_->it = seenLinkingSolutions.find(linkSol);
	    //objVal = model_->it->second.lowerObjVal1;
	    objVal = model_->seenLinkingSolutions[linkSol].lowerObjValue; 
	    //objVal = seenLinkingSolutions.find(linkSol).
	    objVal_ = objVal;
	    std::copy(model_->seenLinkingSolutions[linkSol].lowerSolution.begin(),
		      model_->seenLinkingSolutions[linkSol].lowerSolution.end(), lowerSol);
	}
	lowerObj = getLowerObj(sol, model_->getLowerObjSense());
	
	if(isIntegral_){
           assert((objVal - lowerObj) <= etol);
	}
	
	LPSolStatus_ = MibSLPSolStatusInfeasible;
	
	//step 15
	/** Current solution is bilevel feasible **/
	if((fabs(objVal - lowerObj) < etol) && (isIntegral_)){
	    LPSolStatus_ = MibSLPSolStatusFeasible;
	    useBilevelBranching_ = false;
	    shouldPrune_ = true;
	    storeSol = MibSRelaxationSol;
	}
	else{
	    memcpy(optLowerSolutionOrd_, lowerSol, sizeof(double) * lN);
	    if(isUpperIntegral_){
	        storeSol = MibSHeurSol;
	    }
	}
	
	if(!shouldPrune_){	
	    //step 18
	    // With all linking variables fixed and an integral solution,
	    // there is nothing to branch on (MibSModel::
	    // findBranchingCandidates()), so the upper-bound problem is
	    // solved and the node pruned (step 23), whatever the parameters,
	    // unless a cut separates the solution first.
	    if((tagInSeenLinkingPool_ != MibSLinkingPoolTagUBIsSolved) &&
	       (((isIntegral_) && (isLinkVarsFixed_)) ||
		((computeBestUBWhenXVarsInt == PARAM_ON) && (isUpperIntegral_)) ||
		((computeBestUBWhenLVarsInt == PARAM_ON)  && (isLinkVarsIntegral_)) ||
		((computeBestUBWhenLVarsFixed == PARAM_ON) && (isLinkVarsFixed_)))){
		if(UBSolver_){
		    UBSolver_ = setUpUBModel(model_->getSolver(), objVal, false);
		}
		else{
		    UBSolver_ =setUpUBModel(model_->getSolver(), objVal, true);
		}

		OsiSolverInterface * UBSolver = UBSolver_;

		remainingTime = timeLimit - model_->broker_->subTreeTimer().getTime();

		if(remainingTime <= etol){
		    // YX: replace shouldPrune_ by timeout
		    model_->setTimeLimitReached();
		    goto TERM_CHECKBILEVELFEAS;
		}
		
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

		//step 19
		startTimeUB = model_->broker_->subTreeTimer().getTime(); 
		UBSolver->branchAndBound();
		model_->timerUB_ += model_->broker_->subTreeTimer().getTime() - startTimeUB;
		model_->counterUB_ ++;
		
		if((feasCheckSolver == "SYMPHONY") && (sym_is_time_limit_reached
						       (dynamic_cast<OsiSymSolverInterface *>
							(UBSolver)->getSymphonyEnvironment()))){
		    // YX: replace shouldPrune_ by timeout
		    model_->setTimeLimitReached();
		    goto TERM_CHECKBILEVELFEAS;
		}

		isUBSolved_ = true;

		if (UBSolver->isProvenOptimal()){
		    isProvenOptimal_ = true;
		    const double * valuesUB = UBSolver->getColSolution();
		    std::copy(valuesUB, valuesUB + uN + lN, shouldStoreValuesUBSol.begin());
		    for (i = 0; i < uN + lN; i++){
			pos = binarySearch(0, uN - 1, i, upperColInd);
			if (pos >= 0){
			    if ((UBSolver->isInteger(i)) &&
				(((valuesUB[i] - floor(valuesUB[i])) < etol) ||
				 ((ceil(valuesUB[i]) - valuesUB[i]) < etol))){
				optUpperSolutionOrd_[pos] = (double) floor(valuesUB[i] + 0.5);
			    }else{
				optUpperSolutionOrd_[pos] = (double) valuesUB[i];
			    }
			}else{
			    pos = binarySearch(0, lN - 1, i, lowerColInd);
			    if ((UBSolver->isInteger(i)) &&
				(((valuesUB[i] - floor(valuesUB[i])) < etol) ||
				 ((ceil(valuesUB[i]) - valuesUB[i]) < etol))){
				optLowerSolutionOrd_[pos] = (double) floor(valuesUB[i] + 0.5);
			    }else{
				optLowerSolutionOrd_[pos] = (double) valuesUB[i];
			    }
			}
		    }
		    objVal = UBSolver->getObjValue() * model_->solver()->getObjSense();
		    storeSol = MibSHeurSol;
		}else{
		    isProvenOptimal_ = false;
		    storeSol = MibSNoSol;
		}
		//step 22
		//Adding x_L to set E
		if(useLinkingSolutionPool && isLinkVarsIntegral_){
		    addSolutionToSeenLinkingSolutionPool
			(MibSLinkingPoolTagUBIsSolved, shouldStoreValuesUBSol, objVal);
		}
		shouldStoreValuesUBSol.clear();
	    
		//step 23
		if(isLinkVarsFixed_){
		    useBilevelBranching_ = false;
		    //isProvenOptimal_ = false;
		    shouldPrune_ = true;
		}	
	    }
	}
    }

 TERM_CHECKBILEVELFEAS:
    
    delete [] lowerSol;

    return storeSol;
}
	    
//#############################################################################
void 
MibSBilevel::gutsOfDestructor()
{

  if(optUpperSolutionOrd_) delete [] optUpperSolutionOrd_;
  if(optLowerSolutionOrd_) delete [] optLowerSolutionOrd_;
  if(upperSolutionOrd_) delete [] upperSolutionOrd_;
  if(lowerSolutionOrd_) delete [] lowerSolutionOrd_;
  if(lSolver_) delete lSolver_;
  if(UBSolver_) delete UBSolver_;
  //delete heuristic_;
}


//#############################################################################
OsiSolverInterface *
MibSBilevel::setUpUBModel(OsiSolverInterface * oSolver, double objValLL,
			      bool newOsi, const double *lpSol)
{
    
    std::string feasCheckSolver =
	model_->MibSPar_->entry(MibSParams::feasCheckSolver);

    OsiSolverInterface * nSolver;

    if (!lpSol){
	lpSol = oSolver->getColSolution();
    }

    int * varType = model_->varType_;

    int i(0), index1(0);
    double value(0.0);

    int uCols(model_->getUpperDim());
    int lCols(model_->getLowerDim());
    int rowNum(model_->getNumOrigCons() + 1);
    int colNum(model_->getNumOrigVars());
    int * uColIndices(model_->getUpperColInd());

    if(newOsi){
	double objSense(model_->getLowerObjSense());
	double uObjSense(1);
        int * lColIndices(model_->getLowerColInd());
	const double * origColLb(model_->getOrigColLb());
	const double * origColUb(model_->getOrigColUb());
	const double * origRowLb(model_->getOrigRowLb());
	const double * origRowUb(model_->getOrigRowUb());
	double * lObjCoeffs(model_->getLowerObjCoeffs());
	const double * uObjCoeffs(oSolver->getObjCoefficients());
	int tmpRowNum(rowNum -1);

	CoinPackedMatrix matrix = *model_->origConstCoefMatrix_;
	matrix.reverseOrdering();

	double * rowUb = new double[rowNum];
        double * rowLb = new double[rowNum];
        double * colUb = new double[colNum];
        double * colLb = new double[colNum];

        CoinZeroN(colUb, colNum);
        CoinZeroN(colLb, colNum);

	/** Set the row bounds **/
	memcpy(rowLb, origRowLb, sizeof(double) * tmpRowNum);
	memcpy(rowUb, origRowUb, sizeof(double) * tmpRowNum);

	//Set the col bounds
	memcpy(colLb, origColLb, sizeof(double) * colNum);
	memcpy(colUb, origColUb, sizeof(double) * colNum);

	for(i = 0; i < uCols; i++){
	    index1 = uColIndices[i];
	    if(varType[index1] == MibSVarLinking){
		colLb[index1] = floor(lpSol[index1] + 0.5);
	        colUb[index1] = colLb[index1];
	    }
	}
    
        if (feasCheckSolver == "Cbc"){
	    nSolver = new OsiCbcSolverInterface();
	}else if (feasCheckSolver == "SYMPHONY"){
#ifdef COIN_HAS_SYMPHONY
	    nSolver = new OsiSymSolverInterface();
#else
	    throw CoinError("SYMPHONY chosen as solver, but it has not been enabled",
			    "setUpUBModel", "MibsBilevel");
#endif
	}else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	    nSolver = new OsiCpxSolverInterface();
#else
	    throw CoinError("CPLEX chosen as solver, but it has not been enabled",
			    "setUpUBModel", "MibsBilevel");
#endif
	}else{
	    throw CoinError("Unknown solver chosen",
			    "setUpUBModel", "MibsBilevel");
	}
    
        int * integerVars = new int[colNum];
        double * objCoeffs = new double[colNum];
        double * newRow = new double[lCols];
        CoinFillN(integerVars, colNum, 0);
        CoinFillN(objCoeffs, colNum, 0.0);
        CoinFillN(newRow, lCols, 0.0);

        int intCnt(0);

	/** Fill in array of integer variables **/
	for(i = 0; i < colNum; i++){
	    if(oSolver->isInteger(i)){
		integerVars[intCnt] = i;
	        intCnt ++;
	    }
	}

        CoinDisjointCopyN(uObjCoeffs, colNum, objCoeffs);
        CoinDisjointCopyN(lObjCoeffs, lCols, newRow);

        for(i = 0; i < lCols; i++){
	    newRow[i] = newRow[i] * objSense;
	}

        rowUb[rowNum-1] = objValLL;
        rowLb[rowNum-1] = -1 * (oSolver->getInfinity());

        CoinPackedMatrix * newMat = new CoinPackedMatrix(false, 0, 0);
        newMat->setDimensions(0, colNum);

        for(i = 0; i < rowNum - 1; i++){
	    newMat->appendRow(matrix.getVector(i));
	}

        CoinPackedVector row;
	for(i = 0; i < lCols; i++){
	    index1 = lColIndices[i];
	    row.insert(index1, newRow[i]);
	}
        newMat->appendRow(row);

        nSolver->loadProblem(*newMat, colLb, colUb,
			     objCoeffs, rowLb, rowUb);

        for(i = 0; i < intCnt; i++){
	    nSolver->setInteger(integerVars[i]);
	}

        nSolver->setObjSense(uObjSense); //1 min; -1 max

        nSolver->setHintParam(OsiDoReducePrint, true, OsiHintDo);
    
        delete [] integerVars;
        delete [] rowUb;
        delete [] rowLb;
        delete [] colUb;
        delete [] colLb;
        delete [] objCoeffs;
        delete [] newRow;
        delete newMat;
    }
    else{
	nSolver = UBSolver_;
	nSolver->setRowUpper(rowNum-1, objValLL);
	for(i = 0; i < uCols; i++){
	    index1 = uColIndices[i];
	    if(varType[index1] == MibSVarLinking){
		value = floor(lpSol[index1] + 0.5);
		nSolver->setColLower(index1, value);
		nSolver->setColUpper(index1, value);
	    }
	}
    }

    return nSolver;

}

//#############################################################################
OsiSolverInterface *
MibSBilevel::setUpModel(OsiSolverInterface * oSolver, bool newOsi,
			const double *lpSol)
{

  /** Create lower-level model with fixed upper-level vars **/

  int probType =
    model_->MibSPar_->entry(MibSParams::bilevelProblemType);

  bool warmStartLL =
    model_->MibSPar_->entry(MibSParams::warmStartLL);

  bool doDualFixing =
    model_->MibSPar_->entry(MibSParams::doDualFixing);

  std::string feasCheckSolver =
    model_->MibSPar_->entry(MibSParams::feasCheckSolver);

  OsiSolverInterface * nSolver;

  double etol(model_->etol_);
  int i(0), j(0), index1(0), index2(0);
  double mult(0.0);
  int uCols(model_->getUpperDim());
  int lRows(model_->getLowerRowNum());
  int lCols(model_->getLowerDim());
  int * uColIndices = model_->getUpperColInd();
  int * lColIndices = model_->getLowerColInd();
  int * lRowIndices = model_->getLowerRowInd();

  double objSense(model_->getLowerObjSense());  
  double * lObjCoeffs = model_->getLowerObjCoeffs();
     
  const CoinPackedMatrix * matrix = oSolver->getMatrixByRow();
  double coeff(0.0);
  if (!lpSol){
     lpSol = oSolver->getColSolution();   
  }
  const double * origRowLb = model_->getOrigRowLb();
  const double * origRowUb = model_->getOrigRowUb();
  const double * origColLb = model_->getOrigColLb();
  const double * origColUb = model_->getOrigColUb();
  const double * lColLbInLProb = model_->getLColLbInLProb();
  const double * lColUbInLProb = model_->getLColUbInLProb();
  const char *origRowSense = model_->getOrigRowSense();
  double * rowUb = new double[lRows];
  double * rowLb = new double[lRows];
  // rowNegated[i]: the solver stores lower-level row i negated (see below)
  std::vector<bool> rowNegated(lRows, false);
  //CoinZeroN(rowUb, lRows);
  //CoinZeroN(rowLb, lRows);
  //CoinZeroN(colUb, lCols);
  //CoinZeroN(colLb, lCols);

  
  if (newOsi){
      /** Set the row bounds **/
      for(i = 0; i < lRows; i++){
	  index1 = lRowIndices[i];
	  rowLb[i] = origRowLb[index1];
	  rowUb[i] = origRowUb[index1];
      }
      
     if (feasCheckSolver == "Cbc"){
	nSolver = new OsiCbcSolverInterface();
     }else if (feasCheckSolver == "SYMPHONY"){
#ifdef COIN_HAS_SYMPHONY
	nSolver = new OsiSymSolverInterface();
#else
	throw CoinError("SYMPHONY chosen as solver, but it has not been enabled",
			"setUpModel", "MibsBilevel");
#endif
     }else if (feasCheckSolver == "CPLEX"){
#ifdef COIN_HAS_CPLEX
	nSolver = new OsiCpxSolverInterface();
#else
	throw CoinError("CPLEX chosen as solver, but it has not been enabled",
			"setUpModel", "MibsBilevel");
#endif
     }else{
	throw CoinError("Unknown solver chosen",
			"setUpModel", "MibsBilevel");
     }

     double * colUb = new double[lCols];
     double * colLb = new double[lCols];
     int * integerVars = new int[lCols];
     double * objCoeffs = new double[lCols];
     
     CoinFillN(integerVars, lCols, 0);
     //CoinZeroN(objCoeffs, lCols);

     // set the col bounds
     if(lColLbInLProb == NULL){
	 for(i = 0; i < lCols; i++){
	     colLb[i] = origColLb[lColIndices[i]];
	     //colUb[i] = origColUb[lColIndices[i]];
	 }
     }
     else{
	 memcpy(colLb, lColLbInLProb, sizeof(double) * lCols);
     }

     if(lColUbInLProb == NULL){
	 for(i = 0; i < lCols; i++){
	     colUb[i] = origColUb[lColIndices[i]];
	 }
     }
     else{
	 memcpy(colUb, lColUbInLProb, sizeof(double) * lCols);
     }
     
     int intCnt(0);
  
     /** Fill in array of lower-level integer variables **/
     for(i = 0; i < lCols; i++){
	index1 = lColIndices[i];
	if(oSolver->isInteger(index1)){
	   integerVars[intCnt] = i;
	   intCnt++;
	}
     }
     
     CoinDisjointCopyN(lObjCoeffs, lCols, objCoeffs);
     /*for(i = 0; i < lCols; i++){
	 objCoeffs[i] = objCoeffs[i] * objSense;
	 }*/
     
     CoinPackedMatrix * newMat = new CoinPackedMatrix(false, 0, 0);
     newMat->setDimensions(0, lCols);
     CoinShallowPackedVector origRow;
     CoinPackedVector row;
     CoinPackedVector rowG2;
     int numElements(0), pos(0);

     for(i = 0; i < lRows; i++){
	 index1 = lRowIndices[i];
	 origRow = matrix->getVector(index1);
	 row = origRow;
	 numElements = row.getNumElements();
	 const int *indices = row.getIndices();
	 const double *elements = row.getElements();
	 for(int j = 0; j < numElements; j++){
	     pos = binarySearch(0, lCols -1, indices[j], lColIndices);
	     if(pos >= 0){
		 rowG2.insert(pos, elements[j]);
	     }
	 }
	 newMat->appendRow(rowG2);
	 rowG2.clear();
	 row.clear();
     }

     /*
       nSolver->assignProblem(newMat, colLb, colUb,
       objCoeffs, rowLb, rowUb);
     */
     
     nSolver->loadProblem(*newMat, colLb, colUb,
			  objCoeffs, rowLb, rowUb);
     
     for(i = 0; i < intCnt; i++){
	nSolver->setInteger(integerVars[i]);
     }
     //nSolver->setInteger(integerVars, intCnt);
     
     nSolver->setObjSense(objSense); //1 min; -1 max
     
     nSolver->setHintParam(OsiDoReducePrint, true, OsiHintDo);

     /*#if 0
     if(0){
	dynamic_cast<OsiCbcSolverInterface *> 
	   (nSolver)->getModelPtr()->messageHandler()->setLogLevel(0);
     }
     else{
#ifdef COIN_HAS_SYMPHONY
	dynamic_cast<OsiSymSolverInterface *> 
	   (nSolver)->setSymParam("prep_level", -1);
	
	dynamic_cast<OsiSymSolverInterface *> 
	   (nSolver)->setSymParam("verbosity", -2);
	
	dynamic_cast<OsiSymSolverInterface *> 
	   (nSolver)->setSymParam("max_active_nodes", 1);
#endif
     }
#endif*/
     delete [] colLb;
     delete [] colUb;
     delete [] integerVars;
     delete [] objCoeffs;
     delete newMat;

  }else{
     nSolver = lSolver_;

     /* SYMPHONY's presolve turns each >= row into a <= row by negating it.
	Versions of SYMPHONY before December 2026 leave these rows negated
	after a solve, and later changes to the row bounds apply to the
	negated rows. Newer versions turn them back. Ask SYMPHONY how each
	row is stored now rather than assume either. */
#ifdef COIN_HAS_SYMPHONY
     if(feasCheckSolver == "SYMPHONY"){
	 sym_environment *env = dynamic_cast<OsiSymSolverInterface *>
	     (nSolver)->getSymphonyEnvironment();
	 char *storedSense = new char[lRows];
	 if(sym_get_row_sense(env, storedSense) ==
	    FUNCTION_TERMINATED_NORMALLY){
	     for(i = 0; i < lRows; i++){
		 index1 = lRowIndices[i];
		 rowNegated[i] = ((origRowSense[index1] == 'G') &&
				  (storedSense[i] == 'L'));
	     }
	 }
	 delete [] storedSense;
     }
#endif

     for(i = 0; i < lRows; i++){
	 index1 = lRowIndices[i];
	 if(rowNegated[i]){
	     rowLb[i] = -origRowUb[index1];
	     rowUb[i] = -origRowLb[index1];
	 }
	 else{
	     rowLb[i] = origRowLb[index1];
	     rowUb[i] = origRowUb[index1];
	 }
     }

  }
  
#if (SYMPHONY_VERSION_MAJOR == 5 && SYMPHONY_VERSION_MINOR >= 7) \
   || SYMPHONY_VERSION_MAJOR >= 6 
  if (feasCheckSolver == "SYMPHONY" && probType == 1 && warmStartLL &&
      !newOsi && doDualFixing){ //Interdiction

     /** Get upper bound from best known (feasible) lower level solution and 
	 try to fix additional variables by sensitivity analysis **/

     std::vector<std::pair<AlpsKnowledge*, double> > solutionPool;
     model_->getKnowledgeBroker()->
	getAllKnowledges(AlpsKnowledgeTypeSolution, solutionPool);

     const double * sol; 
     double Ub(objSense*nSolver->getInfinity());
     BlisSolution* blisSol;
     std::vector<std::pair<AlpsKnowledge*, double> >::const_iterator si;
     for (si = solutionPool.begin(); si != solutionPool.end(); ++si){
	blisSol = dynamic_cast<BlisSolution*>(si->first);
	sol = blisSol->getValues();
	for (i = 0; i < uCols; i++){
	   if (lpSol[uColIndices[i]] > 1 - etol &&
	       sol[lColIndices[i]] > 1-etol){
	      break;
	   }
	}
	if (i == uCols && -objSense*blisSol->getQuality() < Ub){
	   Ub = -objSense*blisSol->getQuality();
	}
     }

     /** Figure out which variables get fixed by the upper level solution **/

     int *newUbInd = new int[uCols];
     int *newLbInd = new int[uCols];
     double *newUbVal = new double[uCols];
     double *newLbVal = new double[uCols];
     double newLb;
     /* The bounds are on columns of the lower-level problem, so the
	index is the position i of the column in that problem, not the
	index uColIndices[i] of the interdiction variable in the full
	problem. Upper-level variable i interdicts lower-level variable i. */
     for (i = 0; i < uCols; i++){
	newUbInd[i] = i;
	newLbInd[i] = i;
	newLbVal[i] = 0;
	if (lpSol[uColIndices[i]] > 1 - etol){
	   newUbVal[i] = 0;
	}else{
	   newUbVal[i] = 1;
	}
     }
	
     /** If we found an upper bound, then do the dual fixing **/

     if (Ub < objSense*nSolver->getInfinity()){
	sym_environment *env = 
	   dynamic_cast<OsiSymSolverInterface *>(nSolver)->getSymphonyEnvironment();

	for (i = 0; i < uCols; i++){
	   if (newUbVal[i] == 1){
	      // Try fixing it to zero
	      newUbVal[i] = 0; 
	      sym_get_lb_for_new_rhs(env, 0, NULL, NULL, uCols, newLbInd,
				     newLbVal, uCols, newUbInd, newUbVal,
				     &newLb);
	      if (objSense*newLb > Ub + etol){
		 //Victory! This variable can be fixed to 1 permanently
		 newLbVal[i] = 1;
	      }
	      //Set upper bound back to 1
	      newUbVal[i] = 1;
	      
	      if (newLbVal[i] == 0){
		 // Try fixing it to one
		 newLbVal[i] = 1;
		 sym_get_lb_for_new_rhs(env, 0, NULL, NULL, uCols, newLbInd,
					newLbVal, uCols, newUbInd, newUbVal,
					&newLb);
		 if (objSense*newLb > Ub + etol){
		    //Victory! This variable can be fixed to 0 permanently
		    newUbVal[i] = 0;
		 }
		 newLbVal[i] = 0;
	      }
	   }
	   
	}
     }
     
     /** Now set the row bounds to account for fixings **/
     
     /** This is probably very frgaile. Assuming interdiction 
	 rows come last. It would be better to set variable 
	 bounds directly, but this doesn't seem to work right now. **/
     int iRowStart = lRows-uCols; 

#if 1
     for(i = iRowStart; i < lRows; i++){
	nSolver->setRowLower(i, newLbVal[i-iRowStart]);
	nSolver->setRowUpper(i, newUbVal[i-iRowStart]);
     }
#else
     for(i = 0; i < uCols; i++){
	nSolver->setColLower(i, newLbVal[i]);
	nSolver->setColUpper(i, newUbVal[i]);
     }
#endif     
     delete[] newUbInd;
     delete[] newLbInd;
     delete[] newUbVal;
     delete[] newLbVal;
  }else{
#endif
     //FIXME: NEED TO GET ROW SENSE HERE
     
     /** Get contribution of upper-level columns **/
      double * upComp = new double[lRows];
      CoinFillN(upComp, lRows, 0.0);

      for(i = 0; i < lRows; i++){
	  index1 = lRowIndices[i];
	  mult = rowNegated[i] ? -1 : 1;
	  for(j = 0; j < uCols; j++){
	      index2 = uColIndices[j];
	      coeff = matrix->getCoefficient(index1, index2);
	      if (coeff != 0){
		  upComp[i] += mult * coeff * lpSol[index2];
	      }
	  }
      }
     
     /** Correct the row bounds to account for fixed upper-level vars **/
     
     for(i = 0; i < lRows; i++){
      if(fabs(rowLb[i] - upComp[i] - floor(rowLb[i] - upComp[i] + 0.5)) < etol){
         nSolver->setRowLower(i, floor(rowLb[i] - upComp[i] + 0.5));
      }else{
         nSolver->setRowLower(i, rowLb[i] - upComp[i]);
      }
      if(fabs(rowUb[i] - upComp[i] - floor(rowUb[i] - upComp[i] + 0.5)) < etol){
         nSolver->setRowUpper(i, floor(rowUb[i] - upComp[i] + 0.5));
      }else{
         nSolver->setRowUpper(i, rowUb[i] - upComp[i]);
      }
     }
     
     delete [] upComp;

#if (SYMPHONY_VERSION_MAJOR == 5 && SYMPHONY_VERSION_MINOR >= 7) \
   || SYMPHONY_VERSION_MAJOR >= 6 
  }
#endif

  //I don't think this is needed
  //if(!getWarmStart())
  //  setWarmStart(nSolver->getWarmStart());

  delete [] rowLb;
  delete [] rowUb;
  
  return nSolver;

}

//#############################################################################
int
MibSBilevel::findIndex(int index, int size, int * indices)
{

  int i(0);
  int pos(-1);

  for(i = 0; i < size; i++){
    if(indices[i] == index)
       pos = i;
  }

  return pos;

}

//#############################################################################
int 
MibSBilevel::binarySearch(int start, int stop, int index, int * indexArray)
{
   int i(0);
   int pos(-1);

  //=========================================================================
  // If the list is short enough, finish with sequential search
  // Otherwise, call binary search recursively
  //=========================================================================

   //FIXME: CHANGED THIS 7/15
   //NOW USES ONLY SEQUENTIAL SEARCH
   //BINARY REQUIRES ORDERED ARRAY
   //OUR ARRAY IS ORDERED BY INTEGERS FIRST, NOT INDICES


   //if((stop - start) < 4){
   if(1){
      for(i = start; i < stop + 1; ++i){
	 if(indexArray[i] == index){
	    pos = i;
	    break;
	 }
      }
      
      return pos;
   }
   else{ 
      
      int midpoint((start + stop)/2);
      int val(indexArray[midpoint]);
      
      if(val == index){
	 pos = midpoint;
	 return pos;
      }
      else if(val > index){
	 pos = binarySearch(start, midpoint - 1, index, indexArray);
      }
      else{
	 pos = binarySearch(midpoint + 1, stop, index, indexArray);
      }
   }
   return pos;
}



//#############################################################################
double
MibSBilevel::getLowerObj(const double * sol, double objSense)
{

   int lCols(model_->getLowerDim());
   int * lColIndices = model_->getLowerColInd();
   double * lObjCoeffs = model_->getLowerObjCoeffs();

   int i(0), index(0);
   double objVal(0.0);


   for(i = 0; i < lCols; i++){
      index = lColIndices[i];
      if(0){
	std::cout << "sol[" << index << "]: " << sol[index] << std::endl;
	std::cout << "lObjCoeff[" << i << "]: " << lObjCoeffs[i] << std::endl;
      }      
      objVal += lObjCoeffs[i] * sol[index];
   }

   return objVal * objSense;

}
//#############################################################################
void
    MibSBilevel::addSolutionToSeenLinkingSolutionPool(MibSLinkingPoolTag solTag, std::vector<double>
				   &shouldStoreValues, double objValue)
{
    int i(0),index(0);
    int uN(model_->upperDim_);
    int * upperColInd = model_->getUpperColInd();
    int * varType = model_->varType_;
    int solType = static_cast<int>(solTag);

    LINKING_SOLUTION linkingSolution;
    
    std::vector<double> linkSol;
    for(i = 0; i < uN; i++){
	index = upperColInd[i];
	if(varType[index] == MibSVarLinking){
	    linkSol.push_back(upperSolutionOrd_[i]);
	}
    }

    tagInSeenLinkingPool_ = solTag;
    linkingSolution.lowerSolution.push_back(0);
    linkingSolution.UBSolution.push_back(0);
    linkingSolution.lowerSolution.clear();
    linkingSolution.UBSolution.clear();
    
    switch(solTag){
    case MibSLinkingPoolTagLowerIsInfeasible:
	{
	    linkingSolution.tag = solType;
	    linkingSolution.lowerObjValue = 0.0;
	    linkingSolution.UBObjValue = 0.0;
	    linkingSolution.lowerSolution.push_back(0);
	    linkingSolution.UBSolution.push_back(0);
	    model_->seenLinkingSolutions[linkSol] = linkingSolution;
	    break;
	}
    case MibSLinkingPoolTagLowerIsFeasible:
	{
	    linkingSolution.tag = solType;
	    linkingSolution.lowerObjValue = objValue;
	    linkingSolution.UBObjValue = 0.0;
	    linkingSolution.lowerSolution = shouldStoreValues;
	    linkingSolution.UBSolution.push_back(0);
	    model_->seenLinkingSolutions[linkSol] = linkingSolution;
	    break;
	}
    case MibSLinkingPoolTagUBIsSolved:
	{
	    model_->seenLinkingSolutions[linkSol].tag = MibSLinkingPoolTagUBIsSolved;
	    model_->seenLinkingSolutions[linkSol].UBObjValue = objValue;
	    if(isProvenOptimal_){
		model_->seenLinkingSolutions[linkSol].UBSolution.clear();
		model_->seenLinkingSolutions[linkSol].UBSolution = shouldStoreValues;
	    }
	    break;
	}
    case MibSLinkingPoolTagIsNotSet:
      	throw CoinError("Linking solution pool tag not set as it should be",
			"addSolutionToSeenLinkingSolutionPool", "MibsBilevel");

    }
}

// #############################################################################
// WIP: not called yet. The bound checks below count the current solution
// twice (currColLb/currColUb are already shifted by sol), index
// currColLb/currColUb by position in w rather than by w->idx[i], and
// assume lower bounds of 0. Fix all three before using this with general
// integer variables.
int MibSBilevel::checkImprovingDirections(const double *sol)
{
	// std::cout << "Curr sol: \n";
	// for (int j = 0; j < 6; j++){
	// 	std::cout << sol[j] << " ";
	// }
	// std::cout << "\n";


	double zerotol(1e-7);

	int i, colIndex, idx;

	int feasIDindex = -1;

	bool isFeasible(true), isLocalOptimal(true);

	OsiSolverInterface *oSolver = model_->solver();
	double infinity(oSolver->getInfinity());

	int *lColIndices(model_->getLowerColInd());

	// std::cout << lColIndices[0] << " " << lColIndices[1] << "\n";

	int *lRowIndices = model_->getLowerRowInd();
	int lCols(model_->getLowerDim());
	int lRows(model_->getLowerRowNum());

	double *rowLb(model_->getOrigRowLb());
	double *rowUb(model_->getOrigRowUb());
	char *origRowSense(model_->getOrigRowSense());

	double *origColLb(model_->getOrigColLb());
	double *origColUb(model_->getOrigColUb());

	double *currColLb = new double[lCols];
	double *currColUb = new double[lCols];
	double *llSol = new double[lCols];
	double *rhsLb = new double[lRows];
	double *rhsUb = new double[lRows];
	double *rhs = new double[lRows];
	double *lhs(new double[lRows]);

	// filling col bounds
	CoinZeroN(currColLb, lCols);
	CoinFillN(currColUb, lCols, infinity);

	for (i = 0; i < lCols; i++)
	{
		colIndex = lColIndices[i];
		currColLb[i] = origColLb[colIndex] - sol[colIndex];
		currColUb[i] = origColUb[colIndex] - sol[colIndex];
		if (origColUb[colIndex] > (infinity / 10))
		{
			currColUb[i] = infinity;
		}
	}
	// G2 and A2G2 may be not available if MibSCutGenerator::getLowerMatrices()
	// have never been called. I hacked in MibSModel to call that function when
	// MibSCutGenerator is registered in BLIS, but there should be a better way
	// MibSCutGenerator *cg = dynamic_cast<MibSCutGenerator>(model_->cutGenerators(0));
	CoinPackedMatrix *G2 = model_->getG2Matrix();
	// Column-ordered view of G2. G2 belongs to the model, so only the copy
	// made here may be freed, and the local object does that on return.
	const CoinPackedMatrix *G2colOrd = G2;
	CoinPackedMatrix G2copy;

	if (!G2->isColOrdered())
	{
		G2copy.reverseOrderedCopyOf(*G2);
		G2colOrd = &G2copy;
	}
	
	CoinPackedMatrix *A2G2 = model_->getLowerConstCoefMatrix(); // A2G2
	double *AGxy = new double[lRows];
	A2G2->times(sol, AGxy);

	// LL constraints are always 'L'
	// modify rhs accordingly
	for (i = 0; i < lRows; i++)
	{
		idx = lRowIndices[i];
		if (origRowSense[idx] == 'G')
		{
			rhs[i] = -1 * rowLb[idx] - AGxy[i];
		}
		else if (origRowSense[idx] == 'L')
		{
			rhs[i] = rowUb[idx] - AGxy[i];
		}
		else
		{
			assert(0);
		}
	}

	for (i = 0; i < lCols; i++)
	{
		idx = lColIndices[i];
		llSol[i] = sol[idx];
	}
	
	IMPROVING_DIRECTION *w;
	for (size_t j = 0; j < model_->seenImprovingDirections.size(); j++)
	{
		w = &(model_->seenImprovingDirections[j]);
		// std::cout << "w: ";
		// std::cout << "---------------\n";
		// for (int i = 0; i < w.idx.size(); i++){
		//     std::cout << w.idx[i] << " : " << w.vals[i] << " ";
		// }
		// std::cout << "\n";
		isFeasible = true;

		for (i = 0; i < w->idx.size(); i++)
		{
			if (w->vals[i] < -llSol[w->idx[i]])
			{
				// std::cout << "is infeasible! delta y < -y \n";
				isFeasible = false;
				break;
			}
		}

		for (i = 0; i < w->idx.size(); i++)
		{
			if ((w->vals[i] + llSol[w->idx[i]] - currColUb[i] > zerotol) ||
				(w->vals[i] + llSol[w->idx[i]] - currColLb[i] < -zerotol))
			{
				// std::cout << "is infeasible! variable bounds \n";
				isFeasible = false;
				break;
			}
		}

		memset(lhs, 0, lRows * sizeof(double));

		const double *elem = G2colOrd->getElements();
		const int *indices = G2colOrd->getIndices();

		for (i = w->idx.size() - 1; i >= 0; --i)
		{
			const CoinBigIndex last = G2colOrd->getVectorLast(w->idx[i]);
			for (CoinBigIndex j = G2colOrd->getVectorFirst(w->idx[i]); j < last; ++j)
				lhs[indices[j]] += w->vals[i] * elem[j];
		}

		for (i = 0; i < lRows; i++)
		{
			if (lhs[i] - rhs[i] > zerotol)
			{
				// std::cout << "is infeasible! \n";
				isFeasible = false;
				break; // w is infeasible
			}
		}

		if (isFeasible){
			isLocalOptimal = false;
			feasIDindex = j;
			break;
		}
	}

	delete[] AGxy;
	delete[] rhsLb;
	delete[] rhsUb;
	delete[] llSol;
	delete[] lhs;
	delete[] rhs;
	delete[] currColLb;
	delete[] currColUb;

	return feasIDindex;
}
