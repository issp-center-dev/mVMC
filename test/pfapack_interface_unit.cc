// Exercise the C++ calls used by the blocked Pfaffian update. Querying the
// workspace passes UPLO and a second, independent one-character argument.
#include "blalink.hh"
#include <initializer_list>
#include <cstdio>
#include <vector>

template<typename T>
bool check(uplo_t uplo, T entry)
{
    T matrix[] = {T(0), -entry, entry, T(0)};
    int pivots[2];
    T query, pfaffian;
    if (skpfa(uplo, 2, matrix, 2, &pfaffian, pivots, &query, -1) != 0 ||
        !(std::real(query) >= 1)) return false;
    std::vector<T> work(static_cast<size_t>(std::real(query)));
    if (skpfa(uplo, 2, matrix, 2, &pfaffian, pivots, work.data(), work.size()) != 0 ||
        pfaffian != entry) return false;

    T factor[] = {T(0), -entry, entry, T(0)};
    if (sktrf(uplo, 2, factor, 2, pivots, &query, -1) != 0 ||
        !(std::real(query) >= 1)) return false;
    work.resize(static_cast<size_t>(std::real(query)));
    if (sktrf(uplo, 2, factor, 2, pivots, work.data(), work.size()) != 0) return false;
    return uplo == BLIS_UPPER ? factor[2] == entry : factor[1] == -entry;
}

int main()
{
    for (uplo_t uplo : {BLIS_LOWER, BLIS_UPPER}) {
        if (!check(uplo, 3.0) || !check(uplo, ccdcmplx(2, -3))) {
            std::fprintf(stderr, "PFAPACK query or factorization failed for UPLO=%c\n", uplo2char(uplo));
            return 1;
        }
    }
    return 0;
}
