// file: sp_complex_to_file.cu
#include <cstdio>
#include <cuda_runtime.h>
#include <cuComplex.h>

#include <thrust/complex.h>
typedef thrust::complex<double> comp;


// Error-check macro
#define CUDA_CHECK(err)                                      \
    do {                                                     \
        cudaError_t err__ = (err);                           \
        if (err__ != cudaSuccess) {                          \
            fprintf(stderr, "CUDA error %s at %s:%d\n",      \
                    cudaGetErrorString(err__), __FILE__, __LINE__); \
            return EXIT_FAILURE;                             \
        }                                                    \
    } while (0)

// ---------- Complex helpers using double2 ----------

__device__ __host__
inline double2 cplx(double re, double im) {
    double2 z; z.x = re; z.y = im; return z;
}

__device__ __host__
inline double2 cadd(double2 a, double2 b) {
    return cplx(a.x + b.x, a.y + b.y);
}

__device__ __host__
inline double2 cmul(double2 a, double2 b) {
    return cplx(a.x*b.x - a.y*b.y,
                a.x*b.y + a.y*b.x);
}

__device__ __host__
inline comp mysqrt(    comp x  )
{
    comp ii = {0.0,1.0}; 
    return ii*thrust::sqrt(-x); 
}

__device__ __host__
inline comp kallentriangle(    comp x,
                        comp y,
                        comp z  )
{
    return x*x + y*y + z*z - 2.0*(x*y + y*z + z*x);
}

__device__ __host__
inline comp omega_func(    comp p, 
                    double m    )
{
    return thrust::sqrt(p*p + m*m);
}

__device__ __host__
inline comp sigma( comp En,
            comp spec_p,
            double mi,
            comp total_P    )
{
    comp A = En - omega_func(spec_p,mi);
    comp B = total_P - spec_p;

    return A*A - B*B;
}


__device__ __host__
inline comp Jfunc( comp z  )
{
    if(z.real()<=0.0)
    {
        return 0.0;
    }
    else if(z.real()>0.0 && z.real()<1.0)
    {
        comp A = -1.0/z;
        comp B = thrust::exp(-1.0/(1.0-z));
        return thrust::exp(A*B);
    }
    else
    {
        return 1.0;
    }
    
    

}

__device__ __host__
inline comp cutoff_function_1( comp sigma_i,
                        double mj, 
                        double mk, 
                        double epsilon_h   )
{

    if(mj==mk && epsilon_h==0.0)
    {
        comp Z = sigma_i/(4.0*mj*mj);
        return Jfunc(Z); 
    }
    else 
    {
        //std::cout<<"went to else"<<std::endl; 
        comp Z = (comp) (1.0 + epsilon_h)*( sigma_i - (comp) std::abs(mj*mj - mk*mk) )/( (mj + mk)*(mj + mk) - std::abs(mj*mj - mk*mk) );
        return Jfunc(Z);
        
    }

    //return 1.0; 

}

__device__ __host__
inline comp GS_pk( comp En, 
            comp p, 
            comp k, 
            double mi,  
            double mj, 
            double mk,
            double eps, //This is the epsilon for OPE
            double epsilon_h //This epsilon is for cutoff function 
        )
{
    comp ii = {0.0,1.0};

    comp sigp = sigma(En, p, mi, 0.0);
    comp sigk = sigma(En, k, mj, 0.0); 

    comp Hp = cutoff_function_1(sigp, mj, mk, epsilon_h);
    comp Hk = cutoff_function_1(sigk, mi, mk, epsilon_h); 

    comp omgp = omega_func(p, mi);
    comp omgk = omega_func(k, mj);

    comp A = En - omgp - omgk; 
    comp zpk = A*A - p*p - k*k - mk*mk; 

    comp pk = p*k; 

    comp num = zpk + ii*eps - 2.0*pk;
    comp denom = zpk + ii*eps + 2.0*pk;

    comp result = - Hp*Hk/(4.0*pk) * thrust::log(num/denom); 
    //comp result = - 1.0/(4.0*pk) * std::log(num/denom); 

    return result; 

}


__device__ __host__
inline comp q2k(   comp sig_i, 
            double mj, 
            double mk   )
{
    comp klntrngle = kallentriangle(sig_i, mj*mj, mk*mk);

    comp sqrtklntrngle = mysqrt(klntrngle); 

    comp denom = 2.0*thrust::sqrt(sig_i);

    return sqrtklntrngle/denom;  
}

__device__ __host__
inline comp M2k_ERE(   double eta_i,
                comp E, 
                comp k, //spectator momentum
                comp total_P,  
                double a, //This is the scattering length
                double r, //This is the effective range 
                double mi, //mass of the spectator  
                double mj, 
                double mk, 
                double eps  )
{
    comp ii = {0.0, 1.0}; 
    double pi = std::acos(-1.0); 

    comp sigk = sigma(E, k, mi, total_P);
    comp q = q2k(sigk + ii*eps, mj, mk); 

    comp num = 8.0*pi*sqrt(sigk);
    comp denom = eta_i*(-1.0/a + r*q*q/2.0 - ii*q); 

    return num/denom; 

}

__device__ __host__ 
comp sigma_b_plus(  double scattering_length_a0i,
                    double mj, 
                    double mk )
{
    comp a0i = scattering_length_a0i; 
    comp firstterm = - 2.0/(a0i*a0i);
    comp secondterm = mj*mj + mk*mk; 
    comp midterm1 = mj*mj - 1.0/(a0i*a0i); 
    comp midterm2 = mk*mk - 1.0/(a0i*a0i); 
    comp thirdterm = 2.0*thrust::sqrt( midterm1*midterm2 );
    comp result = firstterm + secondterm + thirdterm;

    return result; 
}

__device__ __host__ 
inline comp qb_i(  comp En, 
            comp sigb, 
            double mi   )
{
    comp klntrngle = kallentriangle(En*En, mi*mi, sigb);

    comp sqrtklntrngle = mysqrt(klntrngle);

    comp denom = 2.0*En; 

    return sqrtklntrngle/denom; 
}

// ---------- Device function: result = func(s, p) ----------
// Replace this with your actual physics/math function.
__device__ double2 func_device(double2 s, double2 p)
{
    // Example: result = s * p
    comp s1 = comp(s.x, s.y); 

    comp En = thrust::sqrt(s1); 
    comp p1 = comp(p.x, p.y); 
    double mi = 1.0; 
    double mj = 1.0; 
    double mk = 1.0; 
    double eps = 0.0; 
    double epsilon_h = 0.0; 
    double scattering_length = 16.0; 

    comp sigb = sigma_b_plus(  scattering_length, mj, mk );
    comp qb = qb_i(En, sigb, mi); 



    comp GS = GS_pk( En, p1, qb, mi, mj, mk, eps, epsilon_h); 
    
    double2 GSval = make_double2(GS.real(), GS.imag()); 
    
    return GSval;
}

// ---------- Kernel: parallel version of triple loop ----------
//
// for (int sint = 0; sint < spoints; ++sint)
//   for (int i = 0; i < 250; ++i)
//     for (int j = 0; j < 250; ++j) {
//        // s complex
//        s   = s_initial + sint * del_s;    // now both re, im step
//        rep = rep_initial + i * del_rep;
//        imp = imp_initial + j * del_imp;
//        p   = rep + i * imp;
//        result = func(s, p);
//     }
//

__global__
void compute_kernel(double s_re_initial, double s_im,
                    double del_s_re,    double del_s_im,
                    double rep_initial, double del_rep,
                    double imp_initial, double del_imp,
                    int spoints,
                    int Ni, int Nj,  // Ni = 250, Nj = 250
                    double2* out)    // out[tid] = result
{
    size_t tid = blockIdx.x * blockDim.x + threadIdx.x;

    size_t NperS = (size_t)Ni * (size_t)Nj;
    size_t Ntot  = (size_t)spoints * NperS;

    if (tid >= Ntot) return;

    // Recover (sint, i, j) from flat index
    int sint   = tid / NperS;
    size_t rem = tid % NperS;
    int i      = rem / Nj;
    int j      = rem % Nj;

    // Complex s:
    double s_re = s_re_initial + sint * del_s_re;
    //double s_im = s_im;// + sint * del_s_im;
    double2 s   = cplx(s_re, s_im);

    // Complex p = rep + i*imp
    double rep  = rep_initial + i * del_rep;
    double imp  = imp_initial + j * del_imp;
    double2 p   = cplx(rep, imp);

    out[tid] = func_device(s, p);
}

// ---------- Host code ----------

int main()
{
    // Fixed grid in rep, imp
    const int Ni = 250;
    const int Nj = 250;
    const size_t NperS = (size_t)Ni * (size_t)Nj;

    int spoints = 1000;  // number of complex s values (outer loop)


    // s(sint) = (s_re_initial + sint*del_s_re)
    //         + i (s_im_initial + sint*del_s_im)
    double s_re_initial = 8.7;
    double s_re_final = 9.1; 
    double del_s_re     = abs(s_re_initial - s_re_final)/spoints;
    double s_im = 0.0;
    double del_s_im     = 0.00;   // set nonzero if imaginary part changes with sint

    // p(rep, imp):
    double rep_initial = -1.01;
    double del_rep     = 0.01;
    double imp_initial = -1.0;
    double del_imp     = 0.01;


    size_t Ntot    = (size_t)spoints * NperS;
    size_t outSize = Ntot * sizeof(double2);

    printf("Total points: spoints * 250 * 250 = %d * %zu = %zu\n",
           spoints, NperS, Ntot);

    // --- Allocate device memory ---
    double2* d_out = nullptr;
    CUDA_CHECK(cudaMalloc(&d_out, outSize));

    // --- Launch kernel ---
    int threadsPerBlock = 256;
    int blocksPerGrid = (int)((Ntot + threadsPerBlock - 1) / threadsPerBlock);

    printf("Launching kernel with %d blocks of %d threads\n",
           blocksPerGrid, threadsPerBlock);

    compute_kernel<<<blocksPerGrid, threadsPerBlock>>>(
        s_re_initial, s_im,
        del_s_re,     del_s_im,
        rep_initial,  del_rep,
        imp_initial,  del_imp,
        spoints,
        Ni, Nj,
        d_out
    );
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());

    // --- Copy results back to host ---
    double2* h_out = (double2*)malloc(outSize);
    if (!h_out) {
        fprintf(stderr, "Host malloc failed\n");
        return EXIT_FAILURE;
    }

    CUDA_CHECK(cudaMemcpy(h_out, d_out, outSize, cudaMemcpyDeviceToHost));

    // --- Write (s, p, result) to file ---
    FILE* fp = fopen("sp_complex_results.dat", "w");
    if (!fp) {
        fprintf(stderr, "Failed to open output file\n");
        return EXIT_FAILURE;
    }

    // header
    fprintf(fp,
        "# s_re  s_im  p_re  p_im  result_re  result_im\n");

    for (int sint = 0; sint < spoints; ++sint) {
        double s_re = s_re_initial + sint * del_s_re;
        //double s_im = s_im_initial + sint * del_s_im;

        for (int i = 0; i < Ni; ++i) {
            double rep = rep_initial + i * del_rep;

            for (int j = 0; j < Nj; ++j) {
                double imp = imp_initial + j * del_imp;

                size_t idx = (size_t)sint * NperS
                           + (size_t)i * Nj
                           + j;

                double2 res = h_out[idx];

                fprintf(fp, "%.16e %.16e %.16e %.16e %.16e %.16e\n",
                        s_re, s_im,
                        rep,  imp,
                        res.x, res.y);
            }
        }
    }

    fclose(fp);
    printf("Wrote results to sp_complex_results.dat\n");

    // Cleanup
    CUDA_CHECK(cudaFree(d_out));
    free(h_out);

    return 0;
}
