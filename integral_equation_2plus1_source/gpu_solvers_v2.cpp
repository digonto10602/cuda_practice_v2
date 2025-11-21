#include <iostream>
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

void cusolverComplex_mat(
    Eigen::MatrixXcd &A1,
    Eigen::MatrixXcd &B1,
    Eigen::MatrixXcd &X1,
    int mat_length,
    int mat_width)
{
    cusolverDnHandle_t cusolverH = nullptr;
    cublasHandle_t cublasH = nullptr;

    const int m = mat_length;
    const int lda = m;
    const int ldb = m;
    const int nrhs = mat_width;

    int somenum = 0;
    cuDoubleComplex* A = new cuDoubleComplex[lda * m];
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            A[somenum++] = make_cuDoubleComplex(A1(j, i).real(), A1(j, i).imag());
        }
    }
    somenum = 0;

    cuDoubleComplex* B = new cuDoubleComplex[ldb * nrhs];
    for (int i = 0; i < nrhs; i++) {
        for (int j = 0; j < ldb; j++) {
            B[somenum++] = make_cuDoubleComplex(B1(j, i).real(), B1(j, i).imag());
        }
    }
    somenum = 0;

    cuDoubleComplex* XC = new cuDoubleComplex[ldb * nrhs];

    cuDoubleComplex *d_A = nullptr;
    cuDoubleComplex *d_tau = nullptr;
    cuDoubleComplex *d_B = nullptr;
    int *devInfo = nullptr;
    cuDoubleComplex *d_work = nullptr;
    int lwork = 0;
    int info_gpu = 0;

    const cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);

    // Create handles
    cusolverStatus_t cusolver_status = cusolverDnCreate(&cusolverH);
    checkCusolverError(cusolver_status, "cusolverDnCreate");

    cublasStatus_t cublas_status = cublasCreate(&cublasH);
    checkCublasError(cublas_status, "cublasCreate");

    // Allocate device memory
    checkCudaError(cudaMalloc((void**)&d_A, sizeof(cuDoubleComplex) * lda * m), "cudaMalloc d_A");
    checkCudaError(cudaMalloc((void**)&d_tau, sizeof(cuDoubleComplex) * m), "cudaMalloc d_tau");
    checkCudaError(cudaMalloc((void**)&d_B, sizeof(cuDoubleComplex) * ldb * nrhs), "cudaMalloc d_B");
    checkCudaError(cudaMalloc((void**)&devInfo, sizeof(int)), "cudaMalloc devInfo");

    // Copy data to device
    checkCudaError(cudaMemcpy(d_A, A, sizeof(cuDoubleComplex) * lda * m, cudaMemcpyHostToDevice), "cudaMemcpy d_A");
    checkCudaError(cudaMemcpy(d_B, B, sizeof(cuDoubleComplex) * ldb * nrhs, cudaMemcpyHostToDevice), "cudaMemcpy d_B");

    // Query workspace size for geqrf
    cusolver_status = cusolverDnZgeqrf_bufferSize(cusolverH, m, m, d_A, lda, &lwork);
    checkCusolverError(cusolver_status, "cusolverDnZgeqrf_bufferSize");
    //std::cout << "Workspace size for geqrf: " << lwork << std::endl;

    // Allocate workspace
    checkCudaError(cudaMalloc((void**)&d_work, sizeof(cuDoubleComplex) * lwork), "cudaMalloc d_work");

    // QR factorization geqrf
    cusolver_status = cusolverDnZgeqrf(cusolverH, m, m, d_A, lda, d_tau, d_work, lwork, devInfo);
    checkCusolverError(cusolver_status, "cusolverDnZgeqrf");
    checkCudaError(cudaDeviceSynchronize(), "cudaDeviceSynchronize after geqrf");

    // Check info_gpu
    checkCudaError(cudaMemcpy(&info_gpu, devInfo, sizeof(int), cudaMemcpyDeviceToHost), "cudaMemcpy info_gpu after geqrf");
    if (info_gpu != 0) {
        std::cerr << "QR factorization failed with info = " << info_gpu << std::endl;
        std::exit(EXIT_FAILURE);
    }
    //std::cout << "QR factorization successful" << std::endl;

    // Query workspace for unmqr
    cusolver_status = cusolverDnZunmqr_bufferSize(
        cusolverH,
        CUBLAS_SIDE_LEFT,
        CUBLAS_OP_C,
        m,
        nrhs,
        m,
        d_A,
        lda,
        d_tau,
        d_B,
        ldb,
        &lwork);
    checkCusolverError(cusolver_status, "cusolverDnZunmqr_bufferSize");
    //std::cout << "Workspace size for unmqr: " << lwork << std::endl;

    // Re-allocate workspace if needed
    checkCudaError(cudaFree(d_work), "cudaFree old d_work");
    checkCudaError(cudaMalloc((void**)&d_work, sizeof(cuDoubleComplex) * lwork), "cudaMalloc d_work (unmqr)");

    // Compute Q^T * B
    cusolver_status = cusolverDnZunmqr(
        cusolverH,
        CUBLAS_SIDE_LEFT,
        CUBLAS_OP_C,
        m,
        nrhs,
        m,
        d_A,
        lda,
        d_tau,
        d_B,
        ldb,
        d_work,
        lwork,
        devInfo);
    checkCusolverError(cusolver_status, "cusolverDnZunmqr");
    checkCudaError(cudaDeviceSynchronize(), "cudaDeviceSynchronize after unmqr");

    checkCudaError(cudaMemcpy(&info_gpu, devInfo, sizeof(int), cudaMemcpyDeviceToHost), "cudaMemcpy info_gpu after unmqr");
    if (info_gpu != 0) {
        std::cerr << "Q^T*B computation failed with info = " << info_gpu << std::endl;
        std::exit(EXIT_FAILURE);
    }
    //std::cout << "Q^T*B computation successful" << std::endl;

    // Solve R \ (Q^T * B) via triangular solver
    cublas_status = cublasZtrsm(
        cublasH,
        CUBLAS_SIDE_LEFT,
        CUBLAS_FILL_MODE_UPPER,
        CUBLAS_OP_N,
        CUBLAS_DIAG_NON_UNIT,
        m,
        nrhs,
        &one,
        d_A,
        lda,
        d_B,
        ldb);
    checkCublasError(cublas_status, "cublasZtrsm");
    checkCudaError(cudaDeviceSynchronize(), "cudaDeviceSynchronize after cublasZtrsm");

    // Copy solution back to host
    checkCudaError(cudaMemcpy(XC, d_B, sizeof(cuDoubleComplex) * ldb * nrhs, cudaMemcpyDeviceToHost), "cudaMemcpy solution");

    // Convert result to Eigen matrix
    std::complex<double> ii = {0.0, 1.0};
    somenum = 0;
    for (int i = 0; i < nrhs; i++) {
        for (int j = 0; j < ldb; j++) {
            X1(j, i) = std::complex<double>(cuCreal(XC[somenum]), cuCimag(XC[somenum]));
            somenum++;
        }
    }

    // Free resources
    cudaFree(d_A);
    cudaFree(d_tau);
    cudaFree(d_B);
    cudaFree(devInfo);
    cudaFree(d_work);

    cublasDestroy(cublasH);
    cusolverDnDestroy(cusolverH);

    //cudaDeviceReset(); // Comment this out if running multiple times

    delete[] A;
    delete[] B;
    delete[] XC;
}
