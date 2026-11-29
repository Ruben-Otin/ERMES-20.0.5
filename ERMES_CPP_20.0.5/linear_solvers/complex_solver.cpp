
#include <iostream>
#include <cmath>
#include <string>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include "complex_solver.h"

#if defined(_WIN32)
    #ifndef NOMINMAX
        #define NOMINMAX
    #endif
    #include <windows.h>
    #include <psapi.h>
#else
    #include <unistd.h>
    #include <sys/resource.h>
#endif

namespace Kratos
{
    int ComplexSolver::msNumNotConverged = 0;

    int  ComplexSolver::NumNotConverged(){ return msNumNotConverged; }
    void ComplexSolver::AddNotConverged(){ msNumNotConverged++;      }

    bool ComplexSolver::Converged() const
    {
        if( mBNorm == 0.00 ) return true;

        return std::isfinite( mResEstimation ) && std::isfinite( mResidualNorm ) && !( mResEstimation > mTolerance );
    }

#if !defined(_WIN32)
    //*********************************************************************
    //* - Value in bytes of a "Name:   1234 kB" line of /proc/self/status ( 0 if not found )
    //*********************************************************************
    static double ProcStatusBytes( const char* Name )
    {
        std::ifstream File( "/proc/self/status" );
        std::string   Line;

        while( std::getline( File, Line ) )
        {
            if( Line.compare( 0, std::string(Name).size(), Name ) == 0 )
            {
                std::istringstream Stream( Line.substr( std::string(Name).size() ) );
                double kB = 0.0;
                Stream >> kB;
                return kB * 1024.0;
            }
        }
        return 0.0;
    }
#endif

    //*********************************************************************
    //* - Memory available to ERMES ( bytes, 0 if unknown ) and the kind of limit
    //*********************************************************************
    double ComplexSolver::MemoryLimitBytes( std::string& Kind )
    {
        double Limit = 0.0;
        Kind = "unknown";

#if defined(_WIN32)
        MEMORYSTATUSEX Status;
        Status.dwLength = sizeof( Status );
        if( GlobalMemoryStatusEx( &Status ) ){ Limit = (double) Status.ullTotalPhys; Kind = "physical memory"; }

        // Job object ( e.g. a batch system or a memory cap set by the user ): limits the committed memory
        JOBOBJECT_EXTENDED_LIMIT_INFORMATION Job;
        if( QueryInformationJobObject( NULL, JobObjectExtendedLimitInformation, &Job, sizeof( Job ), NULL ) )
        {
            double JobLimit = 0.0;
            if( Job.BasicLimitInformation.LimitFlags & JOB_OBJECT_LIMIT_PROCESS_MEMORY ) JobLimit = (double) Job.ProcessMemoryLimit;
            if( Job.BasicLimitInformation.LimitFlags & JOB_OBJECT_LIMIT_JOB_MEMORY )
            {
                if( JobLimit == 0.0 || (double) Job.JobMemoryLimit < JobLimit ) JobLimit = (double) Job.JobMemoryLimit;
            }
            if( JobLimit > 0.0 && ( Limit == 0.0 || JobLimit < Limit ) ){ Limit = JobLimit; Kind = "job memory limit"; }
        }
#else
        const long Pages    = sysconf( _SC_PHYS_PAGES );
        const long PageSize = sysconf( _SC_PAGE_SIZE  );
        if( Pages > 0 && PageSize > 0 ){ Limit = (double) Pages * (double) PageSize; Kind = "physical memory"; }

        // cgroup v2 ( containers, batch systems )
        std::ifstream CGroup( "/sys/fs/cgroup/memory.max" );
        std::string   Value;
        if( CGroup >> Value && Value != "max" )
        {
            const double CGroupLimit = atof( Value.c_str() );
            if( CGroupLimit > 0.0 && ( Limit == 0.0 || CGroupLimit < Limit ) ){ Limit = CGroupLimit; Kind = "cgroup memory limit"; }
        }

        // Address space limit ( ulimit -v )
        struct rlimit RLimit;
        if( getrlimit( RLIMIT_AS, &RLimit ) == 0 && RLimit.rlim_cur != RLIM_INFINITY )
        {
            const double ASLimit = (double) RLimit.rlim_cur;
            if( Limit == 0.0 || ASLimit < Limit ){ Limit = ASLimit; Kind = "address space limit"; }
        }
#endif
        return Limit;
    }

    //*********************************************************************
    //* - Memory in use now, counted as the limit of that kind counts it ( bytes, 0 if unknown )
    //*********************************************************************
    double ComplexSolver::MemoryInUseBytes( const std::string& Kind )
    {
#if defined(_WIN32)
        PROCESS_MEMORY_COUNTERS Counters;
        if( !GetProcessMemoryInfo( GetCurrentProcess(), &Counters, sizeof( Counters ) ) ) return 0.0;

        // A job limit counts committed memory; physical memory is counted by the working set
        return ( Kind == "job memory limit" ) ? (double) Counters.PagefileUsage : (double) Counters.WorkingSetSize;
#else
        return ( Kind == "address space limit" ) ? ProcStatusBytes( "VmSize:" ) : ProcStatusBytes( "VmRSS:" );
#endif
    }

    //*********************************************************************
    //* - Peak memory of this process so far ( bytes, 0 if unknown )
    //*********************************************************************
    double ComplexSolver::PeakMemoryBytes( const std::string& Kind )
    {
#if defined(_WIN32)
        PROCESS_MEMORY_COUNTERS Counters;
        if( !GetProcessMemoryInfo( GetCurrentProcess(), &Counters, sizeof( Counters ) ) ) return 0.0;
        return ( Kind == "job memory limit" ) ? (double) Counters.PeakPagefileUsage : (double) Counters.PeakWorkingSetSize;
#else
        return ( Kind == "address space limit" ) ? ProcStatusBytes( "VmPeak:" ) : ProcStatusBytes( "VmHWM:" );
#endif
    }

    //*********************************************************************
    //* - Initializing private properties
    //*********************************************************************    
    ComplexSolver::ComplexSolver( unsigned int NumThreads, unsigned int MaxIterations, unsigned int StepIterations, double Tolerance, String& Precond )
    {
        mNumThreads      = NumThreads;
		mMaxIterations   = MaxIterations;
		mStepIterations  = StepIterations;
        mTolerance       = Tolerance; 
        mResidualNorm    = 0.0;
		mResEstimation   = 0.0;
        msPreconditioner = Precond;

		mWriteSolutionEveryStep = false;
    }

    //*********************************************************************
    //* - Show info
    //*********************************************************************    
    void ComplexSolver::PrintInfo()
    {
        // mResEstimation : relative residual estimated by the iterative recurrence ( used as stopping criterion )
        // mResidualNorm  : true residual ||b - A*x|| recomputed after the iterations
        const double TrueRelResidual = ( mBNorm != 0.00 ) ? ( mResidualNorm / mBNorm ) : 0.00;

        const bool Breakdown = !std::isfinite( mResEstimation ) || !std::isfinite( mResidualNorm );

        if (mBNorm == 0.00)
        {
            std::cout << "!!!!!!!!!!!!!!! ||b|| = 0 !!!!!!!!!!!!!!!" << std::endl;
        }
        else if ( Breakdown )
        {
            // NaN / Inf: previous versions reported this case as "CONVERGENCE ACHIEVED" because NaN > tol is false
            std::cout << "!!!!!!!!!!! SOLVER BREAKDOWN ( NaN / Inf ) !!!!!!!!!!!" << std::endl;
			std::cout << std::endl;
            std::cout << "||b||             = " << mBNorm          << std::endl;
            std::cout << "||Ax-b||          = " << mResidualNorm   << std::endl;
			std::cout << "Solver estimation = " << mResEstimation  << std::endl;
        }
        else if (mResEstimation > mTolerance)
        {
            std::cout << "!!!!!!!!!!! NO CONVERGENCE !!!!!!!!!!!" << std::endl;
			std::cout << std::endl;
            std::cout << "||b||             = " << mBNorm          << std::endl;
            std::cout << "||Ax-b||          = " << mResidualNorm   << std::endl;
            std::cout << "||Ax-b||/||b||    = " << TrueRelResidual << std::endl;
			std::cout << "Solver estimation = " << mResEstimation  << std::endl;
        }
        else
        {
            std::cout << "--------> CONVERGENCE ACHIEVED <-------- " << std::endl;  
            std::cout << std::endl;
            std::cout << "||b||             = " << mBNorm          << std::endl;
            std::cout << "||Ax-b||          = " << mResidualNorm   << std::endl;
            std::cout << "||Ax-b||/||b||    = " << TrueRelResidual << std::endl;
			std::cout << "Solver estimation = " << mResEstimation  << std::endl;

            // Residual gap: the recursively updated residual can drift away from the true one ( rounding in BiCG/QMR ).
            if( TrueRelResidual > 10.0 * mTolerance )
            {
                std::cout << std::endl;
                std::cout << "Warning: true residual ||Ax-b||/||b|| is more than 10x the tolerance ( residual gap )." << std::endl;
                std::cout << "         The solution may be less accurate than the solver estimation suggests."      << std::endl;
            }
        }

        std::cout << std::endl;
        std::cout << "Max. iterations: " << mMaxIterations << std::endl;
        std::cout << "Tolerance      : " << mTolerance     << std::endl;
        std::cout << "Problem size   : " << mProblemSize   << std::endl;
        std::cout << std::endl;
        std::cout << "Iterations     : " << mIterationNumber                      << std::endl;
        std::cout << "Time spent     : " << difftime(mcEnd,mcStart) << " seconds" << std::endl;
        std::cout << std::endl; 
    }

    //***********************************************************
    //* - Initialization of iterative solver
    //***********************************************************
    bool ComplexSolver::IniSolver( const char* SolverName, ComplexMatrixType& A, ComplexVectorType& b )
    {
        // The direct solver ( "Direct sparse LU..." ) uses no preconditioner
        const bool Direct = ( std::string( SolverName ).find( "Direct" ) != std::string::npos );

        std::cout << ( Direct ? "Direct solver   : " : "Iterative solver: " ) << SolverName << std::endl;

        if( !Direct ) std::cout << "Preconditioner  : " << msPreconditioner << std::endl;
        std::cout << std::endl;

        mProblemSize     = b.size();
        mIterationNumber = 0;
        mInfoCount       = 0;
 
        time(&mcStart);

        mBNorm = sqrt(cTwoNorm(b));

        if (mBNorm == 0.00) 
        {
            time(&mcEnd);
            return false;
        }

        return true;
    }

	//***********************************************************
    //* - Write the x_vector every step iteration
    //***********************************************************
    void ComplexSolver::SetWriteStepResult( bool ToWriteStepResult )
    {
		mWriteSolutionEveryStep = ToWriteStepResult;
    }

    //***********************************************************
    //* - Finishing iterative solver
    //***********************************************************
    void ComplexSolver::FinishSolver()
    {
        time(&mcEnd);
        std::cout << std::endl;
        PrintInfo();

        // A NaN/Inf solution is useless: stop with a failure status instead of writing garbage results
        if( ( mBNorm != 0.00 ) && ( !std::isfinite( mResEstimation ) || !std::isfinite( mResidualNorm ) ) )
        {
            std::cout << "ERMES analysis stopped with an error." << std::endl;
            std::cerr << "ERMES error: iterative solver breakdown ( NaN / Inf )" << std::endl;
            exit( EXIT_FAILURE );
        }

        // Not converged: the results are written, but ERMES returns ERMES_EXIT_NOT_CONVERGED at the end ( main.cpp )
        if( !Converged() ) AddNotConverged();
    }

}