// file: query_device_limits.cu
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

int main() {
    int device = 0;
    CUDA_CHECK(cudaGetDevice(&device));

    cudaDeviceProp prop;
    CUDA_CHECK(cudaGetDeviceProperties(&prop, device));

    printf("Using device %d: %s\n\n", device, prop.name);

    printf("Max threads per block: %d\n", prop.maxThreadsPerBlock);
    printf("Max threads dim (per block): x=%d, y=%d, z=%d\n",
           prop.maxThreadsDim[0],
           prop.maxThreadsDim[1],
           prop.maxThreadsDim[2]);

    printf("Max grid size (blocks): x=%d, y=%d, z=%d\n",
           prop.maxGridSize[0],
           prop.maxGridSize[1],
           prop.maxGridSize[2]);

    printf("Multiprocessors (SMs): %d\n", prop.multiProcessorCount);
    printf("Warp size: %d\n", prop.warpSize);

    return 0;
}
