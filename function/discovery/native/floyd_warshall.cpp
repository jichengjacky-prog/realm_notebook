// Preserve Rosetta's k, j, i traversal and Python min(current, candidate)
// semantics. Compile without fast-math or floating-point reassociation.
#include <cstddef>

extern "C" int rosetta_floyd_warshall(std::size_t n, double* distances) {
    if (n > 4096 || (n != 0 && distances == nullptr)) {
        return 1;
    }
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                const double candidate = distances[i*n+k] + distances[k*n+j];
                double& current = distances[i*n+j];
                // Retain the first argument on ties and unordered comparisons,
                // including signed zeros and NaNs, exactly as Python min does.
                if (candidate < current) {
                    current = candidate;
                }
            }
        }
    }
    return 0;
}
