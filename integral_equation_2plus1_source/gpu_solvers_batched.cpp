#include <iostream>
#include <vector>
#include <cuda_runtime.h>
#include <cusolverDn.h>
#include <cublas_v2.h>
#include <complex>

inline void checkCudaError(cudaError_t status, const char* msg) {
    if (status != cudaSuccess) {
        std::cerr << "CUDA error: " << msg << " - " << cudaGetErrorString(status) << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

inline void checkCusolverError(cusolverStatus_t status, const char* msg) {
    if (status != CUSOLVER_STATUS_SUCCESS) {
        std::cerr << "cuSOLVER error: " << msg << " - code " << status << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

inline void checkCublasError(cublasStatus_t status, const char* msg) {
    if (status != CUBLAS_STATUS_SUCCESS) {
        std::cerr << "cuBLAS error: " << msg << " - code " << status << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void cusolverBatchedComplex_mat(
    std::vector<Eigen::MatrixXcd> &A_vec,
    std::vector<Eigen::MatrixXcd> &B_vec,
    std::vector<Eigen::MatrixXcd> &X_vec,
    int mat_length,
    int nrhs)
{
    cusolverDnHandle_t cusolverH = nullptr;
    cublasHandle_t cublasH = nullptr;

    const int m = mat_length;
    const int lda = m;
    const int ldb = m;

    int batchSize = static_cast<int>(A_vec.size());

    // Flatten input matrices and prepare arrays of pointers for device
    cuDoubleComplex* d_Aarray[batchSize];
    cuDoubleComplex* d_Barray[batchSize];

    cuDoubleComplex* d_A = nullptr;
    cuDoubleComplex* d_B = nullptr;

    // Flatten and copy A and B data to device arrays
    size_t mat_size_A = sizeof(cuDoubleComplex)*lda*m*batchSize;
    size_t mat_size_B = sizeof(cuDoubleComplex)*ldb*nrhs*batchSize;

    checkCudaError(cudaMalloc(&d_A, mat_size_A), "cudaMalloc d_A batched");
    checkCudaError(cudaMalloc(&d_B, mat_size_B), "cudaMalloc d_B batched");

    std::vector<cuDoubleComplex> h_A(lda*m*batchSize);
    std::vector<cuDoubleComplex> h_B(ldb*nrhs*batchSize);

    for (int b=0; b<batchSize; b++) {
        int offsetA = b * lda * m;
        int offsetB = b * ldb * nrhs;
        int count=0;
        for (int i=0; i<m; i++) {
            for (int j=0; j<m; j++) {
                h_A[offsetA+count++] = make_cuDoubleComplex(A_vec[b](j,i).real(), A_vec[b](j,i).imag());
            }
        }
        count=0;
        for (int i=0; i<nrhs; i++) {
            for (int j=0; j<ldb; j++) {
                h_B[offsetB+count++] = make_cuDoubleComplex(B_vec[b](j,i).real(), B_vec[b](j,i).imag());
            }
        }
    }
    checkCudaError(cudaMemcpy(d_A, h_A.data(), mat_size_A, cudaMemcpyHostToDevice), "cudaMemcpy A batched");
    checkCudaError(cudaMemcpy(d_B, h_B.data(), mat_size_B, cudaMemcpyHostToDevice), "cudaMemcpy B batched");

    // Prepare array of pointers on device for batch
    cuDoubleComplex** d_Aarray_dev = nullptr;
    cuDoubleComplex** d_Barray_dev = nullptr;

    // Create host arrays of device pointers
    for (int b=0; b<batchSize; b++) {
        d_Aarray[b] = d_A + b*lda*m;
        d_Barray[b] = d_B + b*ldb*nrhs;
    }

    checkCudaError(cudaMalloc(&d_Aarray_dev, sizeof(cuDoubleComplex*)*batchSize), "cudaMalloc d_Aarray_dev");
    checkCudaError(cudaMalloc(&d_Barray_dev, sizeof(cuDoubleComplex*)*batchSize), "cudaMalloc d_Barray_dev");

    checkCudaError(cudaMemcpy(d_Aarray_dev, d_Aarray, sizeof(cuDoubleComplex*)*batchSize, cudaMemcpyHostToDevice), "cudaMemcpy d_Aarray_dev");
    checkCudaError(cudaMemcpy(d_Barray_dev, d_Barray, sizeof(cuDoubleComplex*)*batchSize, cudaMemcpyHostToDevice), "cudaMemcpy d_Barray_dev");

    // Allocate tau array for each batch (length m)
    cuDoubleComplex* d_tau = nullptr;
    checkCudaError(cudaMalloc(&d_tau, sizeof(cuDoubleComplex)*m*batchSize), "cudaMalloc d_tau");

    // Allocate devInfo array (int) for each batch
    int* d_devInfo = nullptr;
    checkCudaError(cudaMalloc(&d_devInfo, sizeof(int)*batchSize), "cudaMalloc d_devInfo");

    // Create handles
    cusolver_status = cusolverDnCreate(&cusolverH);
    checkCusolverError(cusolver_status, "cusolverDnCreate");

    cublas_status = cublasCreate(&cublasH);
    checkCublasError(cublas_status, "cublasCreate");

    // Query workspace size for batched geqrf
    int lwork = 0;
    cusolver_status = cusolverDnZgeqrfBatched_bufferSize(cusolverH, m, m, d_Aarray_dev, lda, &lwork, batchSize);
    checkCusolverError(cusolver_status, "cusolverDnZgeqrfBatched_bufferSize");
    std::cout << "Workspace size for batched geqrf: " << lwork << std::endl;

    cuDoubleComplex* d_work = nullptr;
    checkCudaError(cudaMalloc(&d_work, sizeof(cuDoubleComplex)*lwork), "cudaMalloc d_work batched");

    // Compute QR factorization batched
    cusolver_status = cusolverDnZgeqrfBatched(cusolverH, m, m, d_Aarray_dev, lda, d_tau, d_work, lwork, d_devInfo, batchSize);
    checkCusolverError(cusolver_status, "cusolverDnZgeqrfBatched");
    checkCudaError(cudaDeviceSynchronize(), "cudaDeviceSynchronize after geqrf batched");

    // Check devInfo results
    std::vector<int> h_info(batchSize);
    checkCudaError(cudaMemcpy(h_info.data(), d_devInfo, sizeof(int)*batchSize, cudaMemcpyDeviceToHost), "cudaMemcpy devInfo batched");
    for (int b=0; b<batchSize; b++) {
        if (h_info[b] != 0) {
            std::cerr << "Batch " << b << ": QR factorization failed with info = " << h_info[b] << std::endl;
            std::exit(EXIT_FAILURE);
        }
    }

    // Compute Q^T*B batched
    cusolver_status = cusolverDnZunmqrBatched(cusolverH, CUBLAS_SIDE_LEFT, CUBLAS_OP_C, m, nrhs, m, d_Aarray_dev, lda, d_tau, d_Barray_dev, ldb, d_work, lwork, d_devInfo, batchSize);
    checkCusolverError(cusolver_status, "cusolverDnZunmqrBatched");
    checkCudaError(cudaDeviceSynchronize(), "cudaDeviceSynchronize after unmqr batched");

    // Check devInfo results for unmqr
    checkCudaError(cudaMemcpy(h_info.data(), d_devInfo, sizeof(int)*batchSize, cudaMemcpyDeviceToHost), "cudaMemcpy devInfo unmqr batched");
    for (int b=0; b<batchSize; b++) {
        if (h_info[b] != 0) {
            std::cerr << "Batch " << b << ": Q^T*B computation failed with info = " << h_info[b] << std::endl;
            std::exit(EXIT_FAILURE);
        }
    }

    // Solve R \ (Q^T * B) with batched cuBLAS trsm
    cublas_status = cublasZtrsmBatched(cublasH, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT,
                m, nrhs,
                &one,
                d_Aarray_dev, lda,
                d_Barray_dev, ldb,
                batchSize);
    checkCublasError(cublas_status, "cublasZtrsmBatched");
    checkCudaError(cudaDeviceSynchronize(), "cudaDeviceSynchronize after cublasZtrsmBatched");

    // Copy solutions back to host and fill X_vec
    std::vector<cuDoubleComplex> h_X(ldb * nrhs * batchSize);
    checkCudaError(cudaMemcpy(h_X.data(), d_B, sizeof(cuDoubleComplex)*ldb*nrhs*batchSize, cudaMemcpyDeviceToHost), "cudaMemcpy solution batched");

    for (int b=0; b<batchSize; b++) {
        int offset = b * ldb * nrhs;
        X_vec[b].resize(m, nrhs);
        for (int col=0; col<nrhs; col++) {
            for (int row=0; row<m; row++) {
                cuDoubleComplex val = h_X[offset + col*ldb + row];
                X_vec[b](row, col) = std::complex<double>(cuCreal(val), cuCimag(val));
            }
        }
    }

    // Free resources
    cudaFree(d_A);
    cudaFree(d_B);
    cudaFree(d_tau);
    cudaFree(d_devInfo);
    cudaFree(d_work);
    cudaFree(d_Aarray_dev);
    cudaFree(d_Barray_dev);

    cusolverDnDestroy(cusolverH);
    cublasDestroy(cublasH);
}
