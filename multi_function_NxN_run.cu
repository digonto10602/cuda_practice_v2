// file: triple_loop_cuda.cu
#include <cstdio>
#include <cuda_runtime.h>

#define CUDA_CHECK(err)                                      \
    do {                                                     \
        cudaError_t err__ = (err);                           \
        if (err__ != cudaSuccess) {                          \
            fprintf(stderr, "CUDA error %s at %s:%d\n",      \
                    cudaGetErrorString(err__), __FILE__, __LINE__); \
            return EXIT_FAILURE;                             \
        }                                                    \
    } while (0)

// ------------------------
// Device-side function
// ------------------------
__device__ double func_device(double s, double2 p)
{
    // TODO: replace this with your real function
    // Example placeholder:
    double r = p.x;          // rep
    double im = p.y;         // imp
    return s * (r * r + im * im);
}

// ------------------------
// Kernel: parallel version of the triple loop
// ------------------------
__global__
void compute_kernel(double s_initial, double del_s,
                    double rep_initial, double del_rep,
                    double imp_initial, double del_imp,
                    int spoints,
                    int Ni, int Nj,   // Ni=250, Nj=250
                    double* out)
{
    size_t tid = blockIdx.x * blockDim.x + threadIdx.x;

    size_t NperS = (size_t)Ni * (size_t)Nj;
    size_t Ntot  = (size_t)spoints * NperS;

    if (tid >= Ntot) return;

    // Recover (sint, i, j) from flat index
    int sint = tid / NperS;
    size_t rem = tid % NperS;
    int i = rem / Nj;
    int j = rem % Nj;

    double s   = s_initial  + sint * del_s;
    double rep = rep_initial + i    * del_rep;
    double imp = imp_initial + j    * del_imp;

    double2 p;
    p.x = rep;
    p.y = imp;

    out[tid] = func_device(s, p);
}



int main()
{
    // Fixed i,j dimensions
    const int Ni = 250;
    const int Nj = 250;
    const size_t NperS = (size_t)Ni * (size_t)Nj;

    // Your step parameters (example values)
    double s_initial   = 1.0;
    double del_s       = 0.01;
    double rep_initial = 1.0;
    double del_rep     = 0.01;
    double imp_initial = 1.0;
    double del_imp     = 0.01;

    // You might have a desired spoints; here we'll just try to
    // use as much memory as possible subject to a maximum spoints:
    int desired_spoints = 1000000;  // replace with what you want

    // ------------------------
    // Query free memory
    // ------------------------
    size_t freeMem, totalMem;
    CUDA_CHECK(cudaMemGetInfo(&freeMem, &totalMem));

    printf("Total GPU mem: %.2f GB\n", totalMem / (1024.0 * 1024.0 * 1024.0));
    printf("Free  GPU mem: %.2f GB\n", freeMem / (1024.0 * 1024.0 * 1024.0));

    // Use some fraction of free memory (leave headroom for other stuff)
    double fraction_to_use = 0.9;
    size_t usableBytes = (size_t)(freeMem * fraction_to_use);

    // We only store 'result' here (double per point).
    // If you also store x arrays, etc., include those in bytesPerPoint.
    size_t bytesPerPoint = sizeof(double);
    size_t maxPoints = usableBytes / bytesPerPoint;

    // max spoints we can afford given Ni, Nj and usable memory:
    size_t max_spoints_by_mem = maxPoints / NperS;

    if (max_spoints_by_mem == 0) {
        fprintf(stderr, "Not enough memory for even one s-slice!\n");
        return EXIT_FAILURE;
    }

    int spoints = (int)max_spoints_by_mem;
    if (spoints > desired_spoints)
        spoints = desired_spoints;

    printf("Using spoints = %d (max possible by mem ≈ %zu)\n",
           spoints, max_spoints_by_mem);

    size_t Ntot = (size_t)spoints * NperS;
    size_t outBytes = Ntot * sizeof(double);

    // ------------------------
    // Allocate result array
    // ------------------------
    double* d_out = nullptr;
    CUDA_CHECK(cudaMalloc(&d_out, outBytes));

    // ------------------------
    // Launch kernel
    // ------------------------
    int threadsPerBlock = 256;
    int blocksPerGrid = (int)((Ntot + threadsPerBlock - 1) / threadsPerBlock);

    printf("Launching kernel with %d blocks of %d threads (Ntot=%zu)\n",
           blocksPerGrid, threadsPerBlock, Ntot);

    compute_kernel<<<blocksPerGrid, threadsPerBlock>>>(
        s_initial, del_s,
        rep_initial, del_rep,
        imp_initial, del_imp,
        spoints,
        Ni, Nj,
        d_out
    );
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());

    // ------------------------
    // Copy some sample results back to check
    // ------------------------
    size_t sampleCount = 5;
    double h_sample[5] = {0};
    CUDA_CHECK(cudaMemcpy(h_sample, d_out,
                          sampleCount * sizeof(double),
                          cudaMemcpyDeviceToHost));

    printf("Sample results:\n");
    for (size_t k = 0; k < sampleCount; ++k) {
        printf("out[%zu] = %f\n", k, h_sample[k]);
    }

    CUDA_CHECK(cudaFree(d_out));
    return 0;
}
