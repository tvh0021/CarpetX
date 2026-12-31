#include "prolongate_3d_rf2_impl.hxx"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <mutex>
#include <sstream>
#include <vector>

namespace CarpetX {

std::ostream &operator<<(std::ostream &os, const centering_t cent) {
  switch (cent) {
  case centering_t::vertex:
    return os << "vertex";
  case centering_t::cell:
    return os << "cell";
  }
  assert(false);
}

std::ostream &operator<<(std::ostream &os, const interpolation_t intp) {
  switch (intp) {
  case interpolation_t::poly:
    return os << "poly";
  case interpolation_t::hermite:
    return os << "hermite";
  case interpolation_t::cons:
    return os << "cons";
  case interpolation_t::eno:
    return os << "eno";
  case interpolation_t::minmod:
    return os << "minmod";
  }
  assert(false);
}

std::ostream &operator<<(std::ostream &os, const fallback_t fb) {
  switch (fb) {
  case fallback_t::none:
    return os << "none";
  case fallback_t::linear:
    return os << "linear";
  }
  assert(false);
}

amrex::Box prolongate_coarse_box(
    const amrex::Box &fine, const amrex::IntVect &ratio,
    const Arith::vect<int, AMREX_SPACEDIM> &required_ghosts) {
  for (int d = 0; d < AMREX_SPACEDIM; ++d)
    assert(ratio.getVect()[d] == 2);
  amrex::Box crse = amrex::coarsen(fine, 2);
  for (int d = 0; d < AMREX_SPACEDIM; ++d)
    crse.grow(d, required_ghosts[d]);
  return crse;
}

Timer &prolongate_get_timer(std::once_flag &have_timers,
                            std::vector<Timer> &timers, const centering_t ci,
                            const centering_t cj, const centering_t ck,
                            const interpolation_t ii, const interpolation_t ij,
                            const interpolation_t ik, const int oi,
                            const int oj, const int ok, const fallback_t fb) {
  const int thread_num = omp_get_thread_num();
  std::call_once(have_timers, [&]() {
    const int num_threads = omp_get_num_threads();
    timers.reserve(num_threads);
    for (int i = 0; i < num_threads; ++i) {
      std::ostringstream buf;
      buf << "prolongate_3d_rf2<[" << ci << "," << cj << "," << ck << "],["
          << ii << "," << ij << "," << ik << "],[" << oi << "," << oj << ","
          << ok << "," << fb << "]>[thread=" << i << "]";
      timers.emplace_back(buf.str());
    }
  });
  return timers.at(thread_num);
}

namespace {

using Arith::pown;

template <centering_t CENT, interpolation_t INTP, int ORDER, typename T>
struct test_interp1d;

template <centering_t CENT, int ORDER, typename T>
struct test_interp1d<CENT, POLY, ORDER, T> {
  test_interp1d() {
    constexpr interp1d<CENT, POLY, ORDER> stencil1d;
    constexpr int nghosts = stencil1d.required_ghosts;
    static_assert(nghosts >= 0);
    constexpr int n = 1 + 2 * (nghosts + 1);
    constexpr int i0 = n / 2;
    std::array<T, n> ysarr;
    T *restrict const ys = &ysarr[i0];

    for (int order = 0; order <= ORDER; ++order) {
      auto f = [&](T x) { return pown(x, order); };
      for (int off = 0; off < 2; ++off) {
        const T rmin = stencil1d.stencil_radius(0, off)[0];
        const T rmax = stencil1d.stencil_radius(0, off)[1];
        assert(rmin <= 0 && rmin >= -nghosts);
        assert(rmax >= 0 && rmax <= +nghosts);
        for (int i = -(nghosts + 1); i <= +(nghosts + 1); ++i) {
          if (i < rmin || i > rmax) {
            ys[i] = 0 / T(0);
          } else {
            T x = i + int(CENT) / T(2);
            ys[i] = f(x);
          }
        }
        T x = int(CENT) / T(4) + off / T(2);
        T y = f(x);
        T y1 = stencil1d(
            [&](int i) {
              assert(i >= rmin);
              assert(i <= rmax);
              return ys[i];
            },
            0, off);
        using std::isfinite;
        assert(isfinite(y1));
        assert(y1 == y);
      }
    }
  }
};

template <int ORDER, typename T> struct test_interp1d<VC, HERMITE, ORDER, T> {
  test_interp1d() {
    constexpr interp1d<VC, HERMITE, ORDER> stencil1d;
    constexpr int nghosts = stencil1d.required_ghosts;
    static_assert(nghosts >= 0);
    constexpr int n = 1 + 2 * nghosts;
    constexpr int i0 = n / 2;
    std::array<T, n + 2> ys;

    for (int order = 0; order <= ORDER - 2; ++order) {
      auto f = [&](T x) { return pown(x, order); };
      for (int off = 0; off < 2; ++off) {
        const auto [rmin, rmax] = stencil1d.stencil_radius(0, off);
        assert(rmin >= -nghosts && rmax <= +nghosts);
        for (int i = -1; i < n + 1; ++i) {
          if (i - i0 < rmin || i - i0 > rmax) {
            ys[i + 1] = 0 / T(0);
          } else {
            T x = (i - i0) + int(VC) / T(2);
            ys[i + 1] = f(x);
          }
        }
        T x = int(VC) / T(4) + off / T(2);
        T y = f(x);
        T y1 = stencil1d([&](int i) { return ys[i0 + 1 + i]; }, 0, off);
        using std::isfinite;
        assert(isfinite(y1));
        const T eps = std::numeric_limits<T>::epsilon();
        const T scale = std::max(std::abs(y), T(1.0));
        assert(std::abs(y1 - y) <= 100 * eps * scale);
      }
    }
  }
};

template <int ORDER, typename T> struct test_interp1d<CC, CONS, ORDER, T> {
  test_interp1d() {
    constexpr interp1d<CC, CONS, ORDER> stencil1d;
    constexpr int nghosts = stencil1d.required_ghosts;
    static_assert(nghosts >= 0);
    constexpr int n = 1 + 2 * (nghosts + 1);
    constexpr int i0 = n / 2;
    std::array<T, n> xsarr, ysarr;
    T *restrict const xs = &xsarr[i0];
    T *restrict const ys = &ysarr[i0];

    for (int order = 0; order <= ORDER; ++order) {
      const auto fint = [&](T x) { return pown(x, order + 1); };
      std::array<T, 2> x1, y1;
      for (int off = 0; off < 2; ++off) {
        const T rmin = stencil1d.stencil_radius(0, off)[0];
        const T rmax = stencil1d.stencil_radius(0, off)[1];
        assert(rmin <= 0 && rmin >= -nghosts);
        assert(rmax >= 0 && rmax <= +nghosts);
        for (int i = -(nghosts + 1); i <= +(nghosts + 1); ++i) {
          if (i < rmin || i > rmax) {
            xs[i] = 0 / T(0);
            ys[i] = 0 / T(0);
          } else {
            T x = i + int(CC) / T(2);
            const T dx = 1;
            const T y = fint(x + dx / 2) - fint(x - dx / 2);
            xs[i] = x;
            ys[i] = y;
          }
        }
        x1[off] = int(CC) / T(4) + off / T(2);
        y1[off] = stencil1d(
            [&](const int i) {
              assert(i >= rmin);
              assert(i <= rmax);
              return ys[i];
            },
            0, off);
        using std::isfinite;
        assert(isfinite(y1[off]));
      }
      assert(y1[0] / 2 + y1[1] / 2 == ys[0]);
      const T dx = x1[1] - x1[0];
      const T yint = fint(x1[1] + dx / 2) - fint(x1[0] - dx / 2);
      assert(y1[0] * dx + y1[1] * dx == yint);
    }
  }
};

template <int ORDER, typename T> struct test_interp1d<VC, CONS, ORDER, T> {
  test_interp1d() {
    constexpr interp1d<VC, CONS, ORDER> stencil1d;
    constexpr int nghosts = stencil1d.required_ghosts;
    static_assert(nghosts >= 0);
  }
};

template <int ORDER, typename T> struct test_interp1d<CC, ENO, ORDER, T> {
  test_interp1d() {
    constexpr interp1d<CC, ENO, ORDER> stencil1d;
    constexpr int nghosts = stencil1d.required_ghosts;
    static_assert(nghosts >= 0);
    constexpr int n = 1 + 2 * nghosts;
    constexpr int i0 = n / 2;
    std::array<T, n + 2> xs, ys;
    static_assert(ORDER % 2 == 0);
    for (int shift = -ORDER / 2; shift <= +ORDER / 2; ++shift) {
      for (int order = 0; order <= ORDER; ++order) {
        const auto fint = [&](T x) { return pown(x, order + 1); };
        std::array<T, 2> x1, y1;
        for (int off = 0; off < 2; ++off) {
          const T rmin = stencil1d.stencil_radius(0, off)[0];
          const T rmax = stencil1d.stencil_radius(0, off)[1];
          assert(rmin >= -nghosts && rmax <= +nghosts);
          assert(rmin == -(ORDER / 2) && rmax == +(ORDER / 2));
          for (int i = -1; i < n + 1; ++i) {
            if (i - i0 < rmin || i - i0 > rmax) {
              xs[i + 1] = 0 / T(0);
              ys[i + 1] = 0 / T(0);
            } else {
              T x = (i - i0) + int(CC) / T(2);
              const T dx = 1;
              xs[i + 1] = x;
              ys[i + 1] = fint(x + dx / 2) - fint(x - dx / 2);
            }
          }
          x1[off] = int(CC) / T(4) + off / T(2);
          y1[off] = stencil1d([&](int i) { return ys[i0 + 1 + i]; }, 0, off);
          using std::isfinite;
          assert(isfinite(y1[off]));
        }
        assert(y1[0] / 2 + y1[1] / 2 == ys[i0 + 1]);
        const T dx = x1[1] - x1[0];
        const T yint = fint(x1[1] + dx / 2) - fint(x1[0] - dx / 2);
        assert(y1[0] * dx + y1[1] * dx == yint);
      }
    }
  }
};

template <typename T> struct test_interp1d<CC, MINMOD, 1, T> {
  test_interp1d() {
    constexpr interp1d<CC, MINMOD, 1> stencil1d;
    constexpr int nghosts = stencil1d.required_ghosts;
    static_assert(nghosts == 1);
    constexpr int n = 1 + 2 * nghosts;
    constexpr int i0 = n / 2;
    std::array<T, n + 2> xs, ys;
    for (int order = 0; order <= 1; ++order) {
      const auto fint = [&](T x) { return pown(x, order + 1); };
      std::array<T, 2> x1, y1;
      for (int off = 0; off < 2; ++off) {
        const T rmin = stencil1d.stencil_radius(0, off)[0];
        const T rmax = stencil1d.stencil_radius(0, off)[1];
        assert(rmin >= -nghosts && rmax <= +nghosts);
        assert(rmin == -1 && rmax == +1);
        for (int i = -1; i < n + 1; ++i) {
          if (i - i0 < rmin || i - i0 > rmax) {
            xs[i + 1] = 0 / T(0);
            ys[i + 1] = 0 / T(0);
          } else {
            T x = (i - i0) + int(CC) / T(2);
            const T dx = 1;
            xs[i + 1] = x;
            ys[i + 1] = fint(x + dx / 2) - fint(x - dx / 2);
          }
        }
        x1[off] = int(CC) / T(4) + off / T(2);
        y1[off] = stencil1d([&](int i) { return ys[i0 + 1 + i]; }, 0, off);
        using std::isfinite;
        assert(isfinite(y1[off]));
      }
      assert(y1[0] / 2 + y1[1] / 2 == ys[i0 + 1]);
      const T dx = x1[1] - x1[0];
      const T yint = fint(x1[1] + dx / 2) - fint(x1[0] - dx / 2);
      assert(y1[0] * dx + y1[1] * dx == yint);
    }
  }
};

} // namespace

// Compiled once here instead of in every prolongate_3d_rf2_impl_*.cxx TU.
void prolongate_run_tests_1d() {
  static std::once_flag tested;
  std::call_once(tested, []() {
    test_interp1d<VC, POLY, 1, CCTK_REAL>();
    test_interp1d<VC, POLY, 3, CCTK_REAL>();
    test_interp1d<VC, POLY, 5, CCTK_REAL>();
    test_interp1d<VC, POLY, 7, CCTK_REAL>();
    test_interp1d<CC, POLY, 1, CCTK_REAL>();
    test_interp1d<CC, POLY, 3, CCTK_REAL>();
    test_interp1d<CC, POLY, 5, CCTK_REAL>();
    test_interp1d<CC, POLY, 7, CCTK_REAL>();
    test_interp1d<VC, HERMITE, 5, CCTK_REAL>();
    test_interp1d<VC, HERMITE, 7, CCTK_REAL>();
    test_interp1d<VC, HERMITE, 9, CCTK_REAL>();
    test_interp1d<VC, CONS, 0, CCTK_REAL>();
    test_interp1d<VC, CONS, 1, CCTK_REAL>();
    test_interp1d<CC, CONS, 0, CCTK_REAL>();
    test_interp1d<CC, CONS, 1, CCTK_REAL>();
    test_interp1d<CC, CONS, 2, CCTK_REAL>();
    test_interp1d<CC, CONS, 3, CCTK_REAL>();
    test_interp1d<CC, CONS, 4, CCTK_REAL>();
    test_interp1d<CC, CONS, 5, CCTK_REAL>();
    test_interp1d<CC, CONS, 6, CCTK_REAL>();
    test_interp1d<CC, CONS, 7, CCTK_REAL>();
    test_interp1d<CC, CONS, 9, CCTK_REAL>();
    test_interp1d<CC, ENO, 2, CCTK_REAL>();
    test_interp1d<CC, MINMOD, 1, CCTK_REAL>();
  });
}

} // namespace CarpetX
