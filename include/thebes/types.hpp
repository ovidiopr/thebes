#pragma once

#include <complex>
#include <vector>
#include <cstddef>
#include <cassert>
#include <Eigen/Dense>

namespace thebes {

using cdouble = std::complex<double>;
using MatrixXcd = Eigen::MatrixXcd;
using MatrixXd = Eigen::MatrixXd;
using VectorXcd = Eigen::VectorXcd;
using VectorXd = Eigen::VectorXd;
using VectorXi = Eigen::VectorXi;
using ArrayXd = Eigen::ArrayXd;
using ArrayXcd = Eigen::ArrayXcd;
using ArrayXXd = Eigen::ArrayXXd;
using ArrayXXcd = Eigen::ArrayXXcd;

constexpr double pi = 3.14159265358979323846264338327950288;
constexpr cdouble I{0.0, 1.0};

// Column-major 3-D array matching MATLAB [n1 x n2 x n3] layout
template <typename T>
class Tensor3 {
 public:
  Tensor3() = default;
  Tensor3(Eigen::Index n1, Eigen::Index n2, Eigen::Index n3, T value = T(0))
      : n1_(n1), n2_(n2), n3_(n3), data_(static_cast<std::size_t>(n1*n2*n3), value) {}

  Eigen::Index dim1() const { return n1_; }
  Eigen::Index dim2() const { return n2_; }
  Eigen::Index dim3() const { return n3_; }
  Eigen::Index size() const { return n1_*n2_*n3_; }

  T& operator()(Eigen::Index i, Eigen::Index j, Eigen::Index k) {
    assert(i < n1_ && j < n2_ && k < n3_);
    return data_[static_cast<std::size_t>(i + n1_*(j + n2_*k))];
  }
  const T& operator()(Eigen::Index i, Eigen::Index j, Eigen::Index k) const {
    assert(i < n1_ && j < n2_ && k < n3_);
    return data_[static_cast<std::size_t>(i + n1_*(j + n2_*k))];
  }

  // 2-D slice (:,:,k) as an Eigen map
  Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>> slice(Eigen::Index k) {
    return {data_.data() + n1_*n2_*k, n1_, n2_};
  }
  Eigen::Map<const Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>> slice(Eigen::Index k) const {
    return {data_.data() + n1_*n2_*k, n1_, n2_};
  }

  T* data() { return data_.data(); }
  const T* data() const { return data_.data(); }

 private:
  Eigen::Index n1_ = 0, n2_ = 0, n3_ = 0;
  std::vector<T> data_;
};

using Tensor3d = Tensor3<double>;
using Tensor3cd = Tensor3<cdouble>;

}  // namespace thebes
