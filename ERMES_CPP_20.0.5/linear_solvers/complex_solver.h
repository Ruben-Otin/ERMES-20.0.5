

#if !defined(COMPLEX_SOLVER_H_INCLUDED)
#define  COMPLEX_SOLVER_H_INCLUDED

#include <complex>
#include <time.h>

#include <memory>

#include "../includes/vector.h"
#include "../includes/csr_matrix.h"
#include "../includes/kratos_string.h"
#include "complex_matrix_operations.h"

#include "../ERMES/Utils/MatrixFileWritting.h"

namespace Kratos
{
    //*********************************************************************
    //* - Base class for complex solvers. 
    //*********************************************************************    
    class ComplexSolver 
    {
        public:

            typedef std::shared_ptr<ComplexSolver> Pointer;

            typedef std::complex<double> ComplexType;

            typedef CSRMatrix<ComplexType> ComplexMatrixType;

            typedef Vector<ComplexType> ComplexVectorType;

            ComplexSolver(unsigned int NumThreads, unsigned int MaxIterations, unsigned int StepIterations, double Tolerance, String& Precond);
    
            virtual void Solve         ( ComplexMatrixType& A,                           ComplexVectorType& b, ComplexVectorType& x ){};
            virtual void Solve_HermSymm( ComplexMatrixType& A, ComplexMatrixType& A_aux, ComplexVectorType& b, ComplexVectorType& x ){};
            virtual void Solve_HermFull( ComplexMatrixType& A, ComplexMatrixType& A_aux, ComplexVectorType& b, ComplexVectorType& x ){};

            virtual ~ComplexSolver(){}

            virtual void PrintInfo();

            bool IniSolver( const char* SolverName, ComplexMatrixType& A, ComplexVectorType& b );

            void SetWriteStepResult( bool ToWriteStepResult );

            void FinishSolver();

            // True if the last solve reached the tolerance ( or ||b|| = 0, where x = 0 is exact )
            bool Converged() const;

            // Number of linear solves of this run that ended without reaching the tolerance. ERMES writes their
            // results and then returns ERMES_EXIT_NOT_CONVERGED instead of EXIT_SUCCESS ( see main.cpp ).
            static int  NumNotConverged();
            static void AddNotConverged();

            // Memory available to ERMES in bytes ( 0 if unknown ): the smallest of the physical memory, a job object
            // limit ( Windows ), the address-space limit ( ulimit -v ) and the cgroup limit ( Linux ). Kind names it.
            static double MemoryLimitBytes( std::string& Kind );

            // Memory in use now, measured the way the limit of that Kind counts it ( 0 if unknown )
            static double MemoryInUseBytes( const std::string& Kind );

            // Peak memory of this process so far, counted the same way ( 0 if unknown )
            static double PeakMemoryBytes( const std::string& Kind );

        protected:

            double mTolerance;
            double mResidualNorm;
            double mBNorm;
            double mResEstimation;

            unsigned int mNumThreads;
            unsigned int mMaxIterations;
            unsigned int mStepIterations;
            unsigned int mIterationNumber;
            unsigned int mProblemSize;

            unsigned short int mInfoCount;

            bool mWriteSolutionEveryStep;

            time_t mcStart;
            time_t mcEnd;

            String msPreconditioner;

            static int msNumNotConverged;
    };
}

// Exit status of a run that finished and wrote its results, but where a linear solve did not reach the tolerance
#define ERMES_EXIT_NOT_CONVERGED 2

#endif 