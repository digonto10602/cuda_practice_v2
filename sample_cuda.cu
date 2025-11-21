// file: vector_add.cu
#include <cstdio>
#include <cstdlib>

#define CUDA_CHECK(err)                                      \
    do {                                                     \
        cudaError_t err__ = (err);                           \
        if (err__ != cudaSuccess) {                          \
            fprintf(stderr, "CUDA error %s at %s:%d\n",      \
                    cudaGetErrorString(err__), __FILE__, __LINE__); \
            exit(EXIT_FAILURE);                              \
        }                                                    \
    } while (0)

// Simple kernel: C[i] = A[i] + B[i]
__global__
void vectorAdd(const float* A, const float* B, float* C, int N) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;  // global thread index
    if (idx < N) {
        C[idx] = A[idx] + B[idx];
    }
}

int main() {
    const int N = 1 << 20;             // number of elements (about 1M)
    const size_t size = N * sizeof(float);

    // Host pointers
    float *h_A, *h_B, *h_C;

    // Allocate host memory
    h_A = (float*)malloc(size);
    h_B = (float*)malloc(size);
    h_C = (float*)malloc(size);

    // Initialize host data
    for (int i = 0; i < N; ++i) {
        h_A[i] = 1.0f;
        h_B[i] = 2.0f;
    }

    // Device pointers
    float *d_A, *d_B, *d_C;

    // Allocate device memory
    CUDA_CHECK(cudaMalloc((void**)&d_A, size));
    CUDA_CHECK(cudaMalloc((void**)&d_B, size));
    CUDA_CHECK(cudaMalloc((void**)&d_C, size));

    // Copy data from host to device
    CUDA_CHECK(cudaMemcpy(d_A, h_A, size, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_B, h_B, size, cudaMemcpyHostToDevice));

    // Configure kernel launch parameters
    int threadsPerBlock = 256;
    int blocksPerGrid = (N + threadsPerBlock - 1) / threadsPerBlock;

    printf("Launching kernel with %d blocks of %d threads (N=%d)\n",
           blocksPerGrid, threadsPerBlock, N);

    // Launch kernel on GPU: all threads run vectorAdd in parallel
    vectorAdd<<<blocksPerGrid, threadsPerBlock>>>(d_A, d_B, d_C, N);

    // Check for launch errors
    CUDA_CHECK(cudaGetLastError());

    // Wait for GPU to finish
    CUDA_CHECK(cudaDeviceSynchronize());

    // Copy result back to host
    CUDA_CHECK(cudaMemcpy(h_C, d_C, size, cudaMemcpyDeviceToHost));

    // Quick correctness check
    bool ok = true;
    for (int i = 0; i < 10; ++i) {
        if (h_C[i] != 3.0f) {
            ok = false;
            break;
        }
    }

    printf("Result: %s\n", ok ? "OK" : "ERROR");

    // Clean up
    CUDA_CHECK(cudaFree(d_A));
    CUDA_CHECK(cudaFree(d_B));
    CUDA_CHECK(cudaFree(d_C));
    free(h_A);
    free(h_B);
    free(h_C);

    return 0;
}
