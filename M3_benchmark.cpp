#include <bits/stdc++.h>
#include "integral_equation_2plus1_source/mphib_testing.h"

#include "integral_equation_2plus1_source/SA_method_2plus1_system.h"

#include "integral_equation_2plus1_source/integral_equations_2plus1_system.h"
//#include "integral_equation_2plus1_source/gpu_solvers_v2.cpp"
#include "integral_equation_2plus1_source/gpu_solvers_batched_streams.cpp"
#include<omp.h>

typedef std::complex<double> comp; 

void test_M3_benchmark_cpu_1node()
{
    bool debug = false; 
    double mi=0, mj=0; 
    int indi=0, indj=0; 
    double m1 = 1.0;
    double m2 = 0.9;//0.99999999990;//0.999; 
    double a0_m1 = 2.0; 
    double a0_m2 = 2.0; 
    double r0_m1 = 0.0; 
    double r0_m2 = 0.0; 
    double eta_1 = 1.0; 
    double eta_2 = 0.5; 
    double K3iso0 = 10000; 
    double K3iso1 = 12000; 

    double En = m1 + m1 + m2 + 0.5;
    double total_P = 0.0; 
    double r = 0; 
    double epsilon_h = 0.0; 
    double eps_for_m2k = 0.0;
    double eps_for_ope = 0.0; 
    double eps_for_cutoff = 0.0; 
    int number_of_points = 2000; 

    double a = 2.0; 
    double m = 1.0; 

    double s_initial = 5.0; 
    double s_final = 9.1; 
    double s_points = 100.0; 
    double del_s = abs(s_initial - s_final)/s_points; 



    for(int i=0; i<s_points; ++i)
    {
        comp s = s_initial + (double)i*del_s; 
        comp En = std::sqrt(s); 

        std::vector<comp> qvec; 
        std::vector<comp> weights; 

        comp kmax = pmom(En, 0.0, m); 
        
        simple_momentum_vector(qvec, weights, 0.0, 0.9*kmax, number_of_points); 
        int size = qvec.size(); 

        Eigen::MatrixXcd Bmat(size, size); 
        Eigen::MatrixXcd negGmat(size, size); 
        Eigen::MatrixXcd dmat(size, size); 

        for(int ii=0; ii<size; ++ii)
        {
            for(int jj=0; jj<size; ++jj)
            {
                comp p = qvec[ii]; 
                comp wp = weights[ii]; 
                comp k = qvec[jj]; 
                comp wk = weights[jj]; 

                comp G = GS_pk(En, p, k, m, m, m, eps_for_ope, eps_for_cutoff); 
                comp M2 = M2k_ERE(eta_2, En, k, total_P, a, 0.0, m, m, m, eps_for_m2k); 

                comp omegak = omega_func(k, m); 
                comp phasespace = wk*k*k/(std::pow(2.0*pi,2.0)*omegak);

                negGmat(ii,jj) = -G; 
                if(ii==jj)
                {
                    Bmat(ii,jj) = 1.0 + phasespace*G*M2; 
                }
                else
                {
                    Bmat(ii,jj) = phasespace*G*M2; 
                }
            }
        }

        if(debug)
        {
            std::cout<<"Bmat"<<std::endl; 
            std::cout<<Bmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
            std::cout<<"Gmat"<<std::endl;
            std::cout<<negGmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
        }

        double relerr; 
        LinearSolver_2(Bmat, dmat, negGmat, relerr);

    }
}

void test_M3_benchmark_cpu_openmp()
{
    bool debug = false; 
    double mi=0, mj=0; 
    int indi=0, indj=0; 
    double m1 = 1.0;
    double m2 = 0.9;//0.99999999990;//0.999; 
    double a0_m1 = 2.0; 
    double a0_m2 = 2.0; 
    double r0_m1 = 0.0; 
    double r0_m2 = 0.0; 
    double eta_1 = 1.0; 
    double eta_2 = 0.5; 
    double K3iso0 = 10000; 
    double K3iso1 = 12000; 

    double En = m1 + m1 + m2 + 0.5;
    double total_P = 0.0; 
    double r = 0; 
    double epsilon_h = 0.0; 
    double eps_for_m2k = 0.0;
    double eps_for_ope = 0.0; 
    double eps_for_cutoff = 0.0; 
    int number_of_points = 2000; 

    double a = 2.0; 
    double m = 1.0; 

    double s_initial = 5.0; 
    double s_final = 9.1; 
    double s_points = 100.0; 
    double del_s = abs(s_initial - s_final)/s_points; 

    int ind = 0; 
    #pragma omp parallel for
    for(ind=0; ind < (int)s_points; ++ind)
    {
        comp s = s_initial + (double)ind*del_s; 
        comp En = std::sqrt(s); 

        std::vector<comp> qvec; 
        std::vector<comp> weights; 

        comp kmax = pmom(En, 0.0, m); 
        
        simple_momentum_vector(qvec, weights, 0.0, 0.9*kmax, number_of_points); 
        int size = qvec.size(); 

        Eigen::MatrixXcd Bmat(size, size); 
        Eigen::MatrixXcd negGmat(size, size); 
        Eigen::MatrixXcd dmat(size, size); 

        for(int ii=0; ii<size; ++ii)
        {
            for(int jj=0; jj<size; ++jj)
            {
                comp p = qvec[ii]; 
                comp wp = weights[ii]; 
                comp k = qvec[jj]; 
                comp wk = weights[jj]; 

                comp G = GS_pk(En, p, k, m, m, m, eps_for_ope, eps_for_cutoff); 
                comp M2 = M2k_ERE(eta_2, En, k, total_P, a, 0.0, m, m, m, eps_for_m2k); 

                comp omegak = omega_func(k, m); 
                comp phasespace = wk*k*k/(std::pow(2.0*pi,2.0)*omegak);

                negGmat(ii,jj) = -G; 
                if(ii==jj)
                {
                    Bmat(ii,jj) = 1.0 + phasespace*G*M2; 
                }
                else
                {
                    Bmat(ii,jj) = phasespace*G*M2; 
                }
            }
        }

        if(debug)
        {
            std::cout<<"Bmat"<<std::endl; 
            std::cout<<Bmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
            std::cout<<"Gmat"<<std::endl;
            std::cout<<negGmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
        }

        double relerr; 
        LinearSolver_2(Bmat, dmat, negGmat, relerr);

    }
}

void test_M3_benchmark_gpu_singlerun()
{
    bool debug = false; 
    double mi=0, mj=0; 
    int indi=0, indj=0; 
    double m1 = 1.0;
    double m2 = 0.9;//0.99999999990;//0.999; 
    double a0_m1 = 2.0; 
    double a0_m2 = 2.0; 
    double r0_m1 = 0.0; 
    double r0_m2 = 0.0; 
    double eta_1 = 1.0; 
    double eta_2 = 0.5; 
    double K3iso0 = 10000; 
    double K3iso1 = 12000; 

    double En = m1 + m1 + m2 + 0.5;
    double total_P = 0.0; 
    double r = 0; 
    double epsilon_h = 0.0; 
    double eps_for_m2k = 0.0;
    double eps_for_ope = 0.0; 
    double eps_for_cutoff = 0.0; 
    int number_of_points = 2000; 

    double a = 2.0; 
    double m = 1.0; 

    double s_initial = 5.0; 
    double s_final = 9.1; 
    double s_points = 100.0; 
    double del_s = abs(s_initial - s_final)/s_points; 



    for(int i=0; i<s_points; ++i)
    {
        comp s = s_initial + (double)i*del_s; 
        comp En = std::sqrt(s); 

        std::vector<comp> qvec; 
        std::vector<comp> weights; 

        comp kmax = pmom(En, 0.0, m); 
        
        simple_momentum_vector(qvec, weights, 0.0, 0.9*kmax, number_of_points); 
        int size = qvec.size(); 

        Eigen::MatrixXcd Bmat(size, size); 
        Eigen::MatrixXcd negGmat(size, size); 
        Eigen::MatrixXcd dmat(size, size); 

        for(int ii=0; ii<size; ++ii)
        {
            for(int jj=0; jj<size; ++jj)
            {
                comp p = qvec[ii]; 
                comp wp = weights[ii]; 
                comp k = qvec[jj]; 
                comp wk = weights[jj]; 

                comp G = GS_pk(En, p, k, m, m, m, eps_for_ope, eps_for_cutoff); 
                comp M2 = M2k_ERE(eta_2, En, k, total_P, a, 0.0, m, m, m, eps_for_m2k); 

                comp omegak = omega_func(k, m); 
                comp phasespace = wk*k*k/(std::pow(2.0*pi,2.0)*omegak);

                negGmat(ii,jj) = -G; 
                if(ii==jj)
                {
                    Bmat(ii,jj) = 1.0 + phasespace*G*M2; 
                }
                else
                {
                    Bmat(ii,jj) = phasespace*G*M2; 
                }
            }
        }

        if(debug)
        {
            std::cout<<"Bmat"<<std::endl; 
            std::cout<<Bmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
            std::cout<<"Gmat"<<std::endl;
            std::cout<<negGmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
        }

        double relerr; 
        //LinearSolver_2(Bmat, dmat, negGmat, relerr);
        cusolverComplex_mat(Bmat, negGmat, dmat, size, size);

    }
}



void test_M3_benchmark_gpu_batched()
{
    bool debug = false; 
    double mi=0, mj=0; 
    int indi=0, indj=0; 
    double m1 = 1.0;
    double m2 = 0.9;//0.99999999990;//0.999; 
    double a0_m1 = 2.0; 
    double a0_m2 = 2.0; 
    double r0_m1 = 0.0; 
    double r0_m2 = 0.0; 
    double eta_1 = 1.0; 
    double eta_2 = 0.5; 
    double K3iso0 = 10000; 
    double K3iso1 = 12000; 

    double En = m1 + m1 + m2 + 0.5;
    double total_P = 0.0; 
    double r = 0; 
    double epsilon_h = 0.0; 
    double eps_for_m2k = 0.0;
    double eps_for_ope = 0.0; 
    double eps_for_cutoff = 0.0; 
    int number_of_points = 1000; 

    double a = 2.0; 
    double m = 1.0; 

    double s_initial = 5.0; 
    double s_final = 9.1; 
    double s_points = 100.0; 
    double del_s = abs(s_initial - s_final)/s_points; 

    int ind = 0; 

    std::vector<Eigen::MatrixXcd> A_vec((int)s_points);
    std::vector<Eigen::MatrixXcd> B_vec((int)s_points); 
    std::vector<Eigen::MatrixXcd> X_vec((int)s_points); 

    #pragma omp parallel for
    for(ind=0; ind < (int)s_points; ++ind)
    {
        comp s = s_initial + (double)ind*del_s; 
        comp En = std::sqrt(s); 

        std::vector<comp> qvec; 
        std::vector<comp> weights; 

        comp kmax = pmom(En, 0.0, m); 
        
        simple_momentum_vector(qvec, weights, 0.0, 0.9*kmax, number_of_points); 
        int size = qvec.size(); 

        Eigen::MatrixXcd Bmat(size, size); 
        Eigen::MatrixXcd negGmat(size, size); 
        Eigen::MatrixXcd dmat(size, size); 

        for(int ii=0; ii<size; ++ii)
        {
            for(int jj=0; jj<size; ++jj)
            {
                comp p = qvec[ii]; 
                comp wp = weights[ii]; 
                comp k = qvec[jj]; 
                comp wk = weights[jj]; 

                comp G = GS_pk(En, p, k, m, m, m, eps_for_ope, eps_for_cutoff); 
                comp M2 = M2k_ERE(eta_2, En, k, total_P, a, 0.0, m, m, m, eps_for_m2k); 

                comp omegak = omega_func(k, m); 
                comp phasespace = wk*k*k/(std::pow(2.0*pi,2.0)*omegak);

                negGmat(ii,jj) = -G; 
                if(ii==jj)
                {
                    Bmat(ii,jj) = 1.0 + phasespace*G*M2; 
                }
                else
                {
                    Bmat(ii,jj) = phasespace*G*M2; 
                }
            }
        }

        if(debug)
        {
            std::cout<<"Bmat"<<std::endl; 
            std::cout<<Bmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
            std::cout<<"Gmat"<<std::endl;
            std::cout<<negGmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
        }

        double relerr; 
        //LinearSolver_2(Bmat, dmat, negGmat, relerr);

        A_vec[ind] = Bmat; 
        B_vec[ind] = negGmat; 

    }

    int size = number_of_points; 
    cusolverBatchedQR_withStreams(A_vec, B_vec, X_vec, size, size);

}

void test_M3_benchmark_gpu_batched_2()
{
    bool debug = false; 
    double mi=0, mj=0; 
    int indi=0, indj=0; 
    double m1 = 1.0;
    double m2 = 0.9;//0.99999999990;//0.999; 
    double a0_m1 = 2.0; 
    double a0_m2 = 2.0; 
    double r0_m1 = 0.0; 
    double r0_m2 = 0.0; 
    double eta_1 = 1.0; 
    double eta_2 = 0.5; 
    double K3iso0 = 10000; 
    double K3iso1 = 12000; 

    double En = m1 + m1 + m2 + 0.5;
    double total_P = 0.0; 
    double r = 0; 
    double epsilon_h = 0.0; 
    double eps_for_m2k = 0.0;
    double eps_for_ope = 0.0; 
    double eps_for_cutoff = 0.0; 
    int number_of_points = 2000; 

    double a = 2.0; 
    double m = 1.0; 

    double s_initial = 5.0; 
    double s_final = 9.1; 
    double s_points = 100.0; 
    double del_s = abs(s_initial - s_final)/s_points; 

    int ind = 0; 

    std::vector<Eigen::MatrixXcd> A_vec((int)s_points);
    std::vector<Eigen::MatrixXcd> B_vec((int)s_points); 
    //std::vector<Eigen::MatrixXcd> X_vec((int)s_points); 

    int total_systems = 100;  // Total number of s-points
    int batch_size = 20;      // Process 10 at a time
    int size = 2000;          // Matrix dimension

    std::vector<Eigen::MatrixXcd> X_vec;
    
    // Define matrix generator lambda
    auto matrix_generator = [&](int idx, Eigen::MatrixXcd& A, Eigen::MatrixXcd& B) {
        // Your matrix generation code here
        comp s = s_initial + (double)idx * del_s;
        comp En = std::sqrt(s);

        std::vector<comp> qvec; 
        std::vector<comp> weights; 

        comp kmax = pmom(En, 0.0, m); 
        
        simple_momentum_vector(qvec, weights, 0.0, 0.9*kmax, number_of_points); 
        int size = qvec.size(); 

        Eigen::MatrixXcd Bmat(size, size); 
        Eigen::MatrixXcd negGmat(size, size); 
        Eigen::MatrixXcd dmat(size, size); 

        for(int ii=0; ii<size; ++ii)
        {
            for(int jj=0; jj<size; ++jj)
            {
                comp p = qvec[ii]; 
                comp wp = weights[ii]; 
                comp k = qvec[jj]; 
                comp wk = weights[jj]; 

                comp G = GS_pk(En, p, k, m, m, m, eps_for_ope, eps_for_cutoff); 
                comp M2 = M2k_ERE(eta_2, En, k, total_P, a, 0.0, m, m, m, eps_for_m2k); 

                comp omegak = omega_func(k, m); 
                comp phasespace = wk*k*k/(std::pow(2.0*pi,2.0)*omegak);

                B(ii,jj) = -G; 
                if(ii==jj)
                {
                    A(ii,jj) = 1.0 + phasespace*G*M2; 
                }
                else
                {
                    A(ii,jj) = phasespace*G*M2; 
                }
            }
        }

        if(debug)
        {
            std::cout<<"Bmat"<<std::endl; 
            std::cout<<Bmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
            std::cout<<"Gmat"<<std::endl;
            std::cout<<negGmat<<std::endl; 
            std::cout<<"============="<<std::endl; 
        }

        double relerr; 
        //LinearSolver_2(Bmat, dmat, negGmat, relerr);

    };

    // Call pipeline solver
    cusolverBatchedQR_pipeline(total_systems, batch_size, size, size, 
                               matrix_generator, X_vec);
    
    // X_vec now contains all 100 solutions
}


int main()
{
    /*----------------------------------------------------*/

    auto start = std::chrono::high_resolution_clock::now();

    test_M3_benchmark_cpu_1node();
    //test_M3_benchmark_cpu_openmp();
    //test_M3_benchmark_gpu_singlerun();
    //test_M3_benchmark_gpu_batched();
    //test_M3_benchmark_gpu_batched_2();

    // Get ending timepoint
    auto end = std::chrono::high_resolution_clock::now();

    // Calculate duration in microseconds
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end - start);

    std::cout << "single cpu: " << duration.count() << " seconds" << std::endl;
    /*----------------------------------------------------*/
    
    /*----------------------------------------------------*/

    start = std::chrono::high_resolution_clock::now();

    //test_M3_benchmark_cpu_1node();
    test_M3_benchmark_cpu_openmp();
    //test_M3_benchmark_gpu_singlerun();
    //test_M3_benchmark_gpu_batched();
    //test_M3_benchmark_gpu_batched_2();

    // Get ending timepoint
    end = std::chrono::high_resolution_clock::now();

    // Calculate duration in microseconds
    duration = std::chrono::duration_cast<std::chrono::seconds>(end - start);

    std::cout << "openmp: " << duration.count() << " seconds" << std::endl;
    /*----------------------------------------------------*/
    /*----------------------------------------------------*/

    start = std::chrono::high_resolution_clock::now();

    //test_M3_benchmark_cpu_1node();
    //test_M3_benchmark_cpu_openmp();
    test_M3_benchmark_gpu_singlerun();
    //test_M3_benchmark_gpu_batched();
    //test_M3_benchmark_gpu_batched_2();

    // Get ending timepoint
    end = std::chrono::high_resolution_clock::now();

    // Calculate duration in microseconds
    duration = std::chrono::duration_cast<std::chrono::seconds>(end - start);

    std::cout << "single run gpu: " << duration.count() << " seconds" << std::endl;
    /*----------------------------------------------------*/
    /*----------------------------------------------------*/

    start = std::chrono::high_resolution_clock::now();

    //test_M3_benchmark_cpu_1node();
    //test_M3_benchmark_cpu_openmp();
    //test_M3_benchmark_gpu_singlerun();
    //test_M3_benchmark_gpu_batched();
    test_M3_benchmark_gpu_batched_2();

    // Get ending timepoint
    end = std::chrono::high_resolution_clock::now();

    // Calculate duration in microseconds
    duration = std::chrono::duration_cast<std::chrono::seconds>(end - start);

    std::cout << "gpu batched: " << duration.count() << " seconds" << std::endl;
    /*----------------------------------------------------*/
    
    
    return 0; 
}