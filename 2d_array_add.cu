// file: matrix_add_2d.cu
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

// C[y, x] = A[y, x] + B[y, x]
__global__
void matrixAdd2D(const float* A, const float* B, float* C,
                 int width, int height)
{
    // 2D thread coordinates in the grid
    int x = blockIdx.x * blockDim.x + threadIdx.x;  // column index
    int y = blockIdx.y * blockDim.y + threadIdx.y;  // row index

    // Guard against threads outside the valid region
    if (x < width && y < height) {
        int idx = y * width + x;  // row-major index
        C[idx] = A[idx] + B[idx];
    }
}

int main() {
    // Example: a 2D "image" of size height x width
    const int width  = 1024;   // number of columns
    const int height = 768;    // number of rows
    const int N = width * height;
    const size_t size = N * sizeof(float);

    // Host memory
    float *h_A = (float*)malloc(size);
    float *h_B = (float*)malloc(size);
    float *h_C = (float*)malloc(size);

    // Initialize host data
    for (int i = 0; i < N; ++i) {
        h_A[i] = 1.0f;
        h_B[i] = 2.0f;
    }

    // Device memory
    float *d_A, *d_B, *d_C;
    CUDA_CHECK(cudaMalloc(&d_A, size));
    CUDA_CHECK(cudaMalloc(&d_B, size));
    CUDA_CHECK(cudaMalloc(&d_C, size));

    // Copy to device
    CUDA_CHECK(cudaMemcpy(d_A, h_A, size, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_B, h_B, size, cudaMemcpyHostToDevice));

    // --- Configure 2D block and grid ---

    // Choose a block size that is:
    // - 2D
    // - multiple of 32 threads total (ideally)
    // - <= 1024 threads per block
    dim3 block(16, 16);  // 16 * 16 = 256 threads per block (good)

    // Grid size so that each pixel is covered by at least one thread
    dim3 grid(
        (width  + block.x - 1) / block.x,
        (height + block.y - 1) / block.y
    );

    printf("Grid: (%d, %d), Block: (%d, %d)\n",
           grid.x, grid.y, block.x, block.y);

    // --- Launch kernel ---
    matrixAdd2D<<<grid, block>>>(d_A, d_B, d_C, width, height);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());

    // Copy result back
    CUDA_CHECK(cudaMemcpy(h_C, d_C, size, cudaMemcpyDeviceToHost));

    // Quick check
    bool ok = true;
    for (int y = 0; y < 3 && ok; ++y) {
        for (int x = 0; x < 3 && ok; ++x) {
            int idx = y * width + x;
            if (h_C[idx] != 3.0f) {
                ok = false;
            }
        }
    }

    printf("Result: %s\n", ok ? "OK" : "ERROR");

    // Cleanup
    CUDA_CHECK(cudaFree(d_A));
    CUDA_CHECK(cudaFree(d_B));
    CUDA_CHECK(cudaFree(d_C));
    free(h_A);
    free(h_B);
    free(h_C);

    return 0;
}
