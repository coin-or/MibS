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

#include <iostream>

#ifdef __GLIBC__
#include <malloc.h>
#endif

#include "CoinError.hpp"

#include "OsiSolverInterface.hpp"
#include "OsiClpSolverInterface.hpp"

#include "MibSConfig.hpp"
#include "MibSModel.hpp"

#if  COIN_HAS_MPI
#include "AlpsKnowledgeBrokerMPI.h"
#else
#include "AlpsKnowledgeBrokerSerial.h"
#endif

//#############################################################################
//#############################################################################

int main(int argc, char* argv[])
{

#ifdef __GLIBC__
   // Inside the subproblem solves, Clp's dual simplex and Cgl's Gomory
   // cut generator allocate the work areas of the LU factorization on
   // every call and free them afterwards. With glibc's default settings,
   // the freed memory at the top of the heap is returned to the system
   // each time and faulted back in on the next call. With many small
   // solves, as with IDICs, this can take a third of the run time.
   // Keeping a pad of 64 MB at the top of the heap avoids it.
   // Setting the pad stops glibc from raising the mmap threshold as
   // larger blocks are freed, so blocks over 128 KB would then be
   // mapped and unmapped on every call. The threshold is therefore set
   // to 32 MB, the most glibc's own adjustment raises it to on 64-bit
   // systems.
   mallopt(M_MMAP_THRESHOLD, 32 * 1024 * 1024);
   mallopt(M_TOP_PAD, 64 * 1024 * 1024);
#endif

   std::cout 
      << "\n========================================================"
      << "\n========================================================"
      << "\nWelcome to MibS (Mixed Integer Bilevel Solver)"
      << "\nCopyright (C) 2007-2023 Lehigh University, Scott DeNegre, Ted Ralphs"
      << "\nand Sahar Tahernejad."
      << "\nAll Rights Reserved."
      << "\nThis software is licensed under the Eclipse Public License. Please see"
      << "\naccompanying file for terms."
      << "\nVersion: " << MIBS_VERSION
      << "\nBuild Date: " << __DATE__
      << "\n==  Alps Version: " << ALPS_VERSION
      << "\n==  Bcps Version: " << BCPS_VERSION
      << "\n==  Blis Version: " << BLIS_VERSION
      << "\n========================================================"
      << "\n========================================================"
      << "\n\n";

    try{
       
      /** Set up lp solver **/
      OsiClpSolverInterface lpSolver;
      lpSolver.getModelPtr()->setDualBound(1.0e10);
      lpSolver.messageHandler()->setLogLevel(0);
      
      /** Create MibS model **/
      MibSModel model;
      model.setSolver(&lpSolver);


#ifdef  COIN_HAS_MPI
      AlpsKnowledgeBrokerMPI broker(argc, argv, model);
#else
      if(argc == 1){
         std::cerr
            << "================================================" << std::endl
            << "Usage:" << std::endl
            << "1)./mibs -Alps_instance file.mps "
            << "-MibS_auxiliaryInfoFile aux_file.aux" << std::endl
            << "2)./mibs -param mibs.par" << std::endl
            << "See https://coin-or.github.io/MibS for more information"
            << std::endl
            << "================================================" << std::endl
            << std::endl;
         return 0;
      }
      AlpsKnowledgeBrokerSerial broker(argc, argv, model, false);
#endif

      if (model.shouldInvokeSolver()){
         broker.search(&model);
         
         std::string solnFile(model.MibSPar()->entry(MibSParams::writeSolnFile));
         if(solnFile.compare("PARAM_NOTSET") != 0){
            char *ptr_solnFile = &solnFile[0];
            broker.printBestSolution(ptr_solnFile);
         }
         broker.printBestSolution();
      }else{
         std::cout << "Solver not invoked due to parameter settings. Exiting..."<< std::endl;
      }
    }
    catch(CoinError& er) {
	std::cerr << "ERROR:" << er.message() << std::endl
		  << " from function " << er.methodName() << std::endl
		  << " from class " << er.className() << std::endl;
    }
    catch(...) {
	std::cerr << "Something went wrong!" << std::endl;
    }

    return 0;
}
