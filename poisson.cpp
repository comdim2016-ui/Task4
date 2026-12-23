#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

namespace {
constexpr double pi = 3.14159265358979323846;
constexpr double tolerance = 1e-8;
constexpr int checkInterval = 10;
constexpr int maxIterations = 100000;

// N отрезков на каждой оси, N+1 узлов с учётом границ.
struct Problem {
    int n;
    int stride;
    double h2;
    double rhsNorm2 = 0.0;
    std::vector<double> exact;
    std::vector<double> rhs;

    explicit Problem(int intervals)
        : n(intervals), stride(n + 1), h2(1.0 / (n * n)),
          exact(stride * stride), rhs(stride * stride) {
        for (int j = 1; j < n; ++j) {
            for (int i = 1; i < n; ++i) {
                int k = j * stride + i;
                exact[k] = std::sin(pi * i / n) * std::sin(pi * j / n);
                // Правая часть уравнения, умноженного на h².
                rhs[k] = -2.0 * pi * pi * h2 * exact[k];
                rhsNorm2 += rhs[k] * rhs[k];
            }
        }
    }
};

inline double neighborSum(const double* u, int k, int stride) {
    return (u[k - 1] + u[k + 1]) + (u[k - stride] + u[k + stride]);
}

inline void update(double* u, const Problem& p, int k, double omega) {
    double gs = 0.25 * (neighborSum(u, k, p.stride) - p.rhs[k]);
    u[k] += omega * (gs - u[k]);
}

double rowResidual2(const double* u, const Problem& p, int j) {
    double sum = 0.0;
    for (int i = 1; i < p.n; ++i) {
        int k = j * p.stride + i;
        double r = neighborSum(u, k, p.stride) - 4.0 * u[k] - p.rhs[k];
        sum += r * r;
    }
    return sum;
}

struct Result {
    int iterations = 0;
    double residual = 0.0;
    int threads = 1;
};

Result sequentialSOR(double* u, const Problem& p, double omega) {
    for (int it = 1; it <= maxIterations; ++it) {
        for (int j = 1; j < p.n; ++j) {
            for (int i = 1; i < p.n; ++i) {
                update(u, p, j * p.stride + i, omega);
            }
        }
        if (it % checkInterval == 0) {
            double sum = 0.0;
            for (int j = 1; j < p.n; ++j) {
                sum += rowResidual2(u, p, j);
            }
            double residual = std::sqrt(sum / p.rhsNorm2);
            if (residual <= tolerance)
                return {it, residual, 1};
            if (!std::isfinite(residual))
                break;
        }
    }
    throw std::runtime_error("Sequential SOR did not converge");
}

Result redBlackSOR(double* u, const Problem& p, double omega, int threads) {
    Result result;
    double sum = 0.0;
    const int n = p.n;
    #pragma omp parallel num_threads(threads)
    {
        #pragma omp single
        {
            result.threads = omp_get_num_threads();
        }
        for (int it = 1; it <= maxIterations; ++it) {
            for (int color = 0; color < 2; ++color) {
                #pragma omp for schedule(static)
                for (int j = 1; j < n; ++j) {
                    // Берём только узлы с (i + j) % 2 == color.
                    int first = 1 + ((j + 1 + color) % 2);
                    for (int i = first; i < n; i += 2) {
                        update(u, p, j * p.stride + i, omega);
                    }
                }
                // Неявный барьер omp for нужен перед сменой цвета.
            }
            if (it % checkInterval == 0) {
                #pragma omp for schedule(static) reduction(+:sum)
                for (int j = 1; j < n; ++j) {
                    sum += rowResidual2(u, p, j);
                }
                #pragma omp single
                {
                    result.residual = std::sqrt(sum / p.rhsNorm2);
                    result.iterations = it;
                    sum = 0.0;
                }
                if (result.residual <= tolerance || !std::isfinite(result.residual))
                    break;
            }
        }
    }
    if (!(result.residual <= tolerance))
        throw std::runtime_error("Red-black SOR did not converge");
    return result;
}

// threads == 0 обозначает обычный построчный ПВР.
double benchmark(const Problem& p, double omega, int threads, int repeats,
                 double oneThreadTime) {
    std::vector<double> u(p.exact.size());
    std::vector<double> times;
    Result result;
    for (int run = 0; run <= repeats; ++run) {
        std::fill(u.begin(), u.end(), 0.0);
        double start = omp_get_wtime();
        result = threads == 0 ? sequentialSOR(u.data(), p, omega)
                              : redBlackSOR(u.data(), p, omega, threads);
        double elapsed = omp_get_wtime() - start;
        if (threads > 0 && result.threads != threads)
            throw std::runtime_error("OpenMP could not provide requested thread count");
        if (run > 0) // Первый запуск прогревает процессор и среду OpenMP.
            times.push_back(elapsed);
    }
    std::sort(times.begin(), times.end());
    double median = (times[(repeats - 1) / 2] + times[repeats / 2]) / 2;
    double error = 0.0;
    for (std::size_t k = 0; k < u.size(); ++k)
        error = std::max(error, std::abs(u[k] - p.exact[k]));

    std::cout << p.n << ',' << (threads == 0 ? "SOR" : "RB-SOR") << ','
              << result.threads << ',' << omega << ',' << result.iterations << ','
              << result.residual << ',' << error << ',' << median << ',';
    if (threads > 0)
        std::cout << (threads == 1 ? 1.0 : oneThreadTime / median);
    std::cout << std::endl;
    return median;
}

int positiveInt(const char* arg, int limit) {
    std::size_t end;
    int value = std::stoi(arg, &end);
    if (arg[end] != '\0' || value < 1 || value > limit)
        throw std::invalid_argument("Integer parameter out of range");
    return value;
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc > 5)
            throw std::invalid_argument("Too many arguments");
        std::vector<int> sizes = {64, 128, 256, 512};
        if (argc > 1)
            sizes = {positiveInt(argv[1], 4096)};
        if (sizes.front() < 2)
            throw std::invalid_argument("N must be at least 2");
        int maxThreads = argc > 2 ? positiveInt(argv[2], omp_get_num_procs())
                                  : std::min(16, omp_get_max_threads());
        int repeats = argc > 3 ? positiveInt(argv[3], 101) : 3;
        double fixedOmega = 0.0;
        if (argc > 4) {
            std::size_t end;
            fixedOmega = std::stod(argv[4], &end);
            if (argv[4][end] != '\0' || !(fixedOmega > 0 && fixedOmega < 2))
                throw std::invalid_argument("Expected 0 < omega < 2");
        }
        omp_set_dynamic(0);
        std::cout << std::setprecision(12)
                  << "N,method,threads,omega,iterations,residual,max_error,seconds,speedup\n";
        for (int n : sizes) {
            Problem p(n);
            double omega = fixedOmega > 0 ? fixedOmega : 2.0 / (1.0 + std::sin(pi / n));
            benchmark(p, omega, 0, repeats, 0);
            double base = benchmark(p, omega, 1, repeats, 0);
            for (int threads = 2; threads < maxThreads; threads *= 2)
                benchmark(p, omega, threads, repeats, base);
            if (maxThreads > 1)
                benchmark(p, omega, maxThreads, repeats, base);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\nUsage: poisson [N [max_threads [repeats [omega]]]]\n";
        return 1;
    }
}
