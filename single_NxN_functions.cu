// file: func_250x250.cu
#include <cstdio>
#include <cuda_runtime.h>
#include <math_constants.h>  // for constants if needed

#define CUDA_CHECK(err)                                      \
    do {                                                     \
        cudaError_t err__ = (err);                           \
        if (err__ != cudaSuccess) {                          \
            fprintf(stderr, "CUDA error %s at %s:%d\n",      \
                    cudaGetErrorString(err__), __FILE__, __LINE__); \
            return EXIT_FAILURE;                             \
        }                                                    \
    } while (0)

// Compute f(x, y) on a 2D grid:
//   u = mapped x in [-1, 1]
//   v = mapped y in [-1, 1]
//   out[y * width + x] = sin(u) * cos(v)
__global__
void computeFunction2D(float* out, int width, int height)
{
    // 2D coordinates in the grid
    int x = blockIdx.x * blockDim.x + threadIdx.x;  // column
    int y = blockIdx.y * blockDim.y + threadIdx.y;  // row

    if (x < width && y < height) {
        int idx = y * width + x;

        // Map pixel indices to continuous coordinates in [-1, 1]
        float u = -1.0f + 2.0f * (float)x / (float)(width  - 1);
        float v = -1.0f + 2.0f * (float)y / (float)(height - 1);

        // Some arbitrary function of (u, v)
        float val = __sinf(u) * __cosf(v);  // fast device math

        out[idx] = val;
    }
}

int main()
{
    const int width  = 250;
    const int height = 250;
    const int N = width * height;
    const size_t size = N * sizeof(float);

    // Host memory
    float* h_out = (float*)malloc(size);
    if (!h_out) {
        fprintf(stderr, "Host allocation failed\n");
        return EXIT_FAILURE;
    }

    // Device memory
    float* d_out = nullptr;
    CUDA_CHECK(cudaMalloc(&d_out, size));

    // Configure 2D block and grid
    dim3 block(16, 16);  // 16x16 = 256 threads per block
    dim3 grid(
        (width  + block.x - 1) / block.x,
        (height + block.y - 1) / block.y
    );

    printf("Running 2D function on %dx%d grid\n", width, height);
    printf("Grid: (%d, %d), Block: (%d, %d)\n",
           grid.x, grid.y, block.x, block.y);

    // Launch kernel
    computeFunction2D<<<grid, block>>>(d_out, width, height);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());

    // Copy result back
    CUDA_CHECK(cudaMemcpy(h_out, d_out, size, cudaMemcpyDeviceToHost));

    // Print a few sample values
    printf("Sample values (top-left 5x5):\n");
    for (int y = 0; y < 5; ++y) {
        for (int x = 0; x < 5; ++x) {
            int idx = y * width + x;
            printf("%8.5f ", h_out[idx]);
        }
        printf("\n");
    }

    // Cleanup
    CUDA_CHECK(cudaFree(d_out));
    free(h_out);

    return 0;
}
