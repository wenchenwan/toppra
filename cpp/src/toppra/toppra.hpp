/**
 * @file toppra.hpp
 * @brief TOPPRA 项目的全局基础类型定义
 *
 * 本文件是整个 TOPPRA 项目的类型基础，定义了：
 *   - 统一的标量类型 value_type（double）
 *   - 基于 Eigen 的向量/矩阵别名（Vector、Matrix、Vectors、Matrices）
 *   - 区间表示类型 Bound / Bounds
 *   - 所有核心类的前向声明与智能指针别名
 *   - 编译期日志宏（零运行时开销）
 *   - 全局数值容差常量
 *
 * 所有其他头文件都直接或间接包含此文件。
 */
#ifndef TOPPRA_TOPPRA_HPP
#define TOPPRA_TOPPRA_HPP

#include <iostream>
#include <limits>
#include <memory>
#include <vector>

#include <Eigen/Core>
#include <Eigen/StdVector>   // 提供 Eigen::aligned_allocator，与 std::vector 配合使用

#include <toppra/export.hpp> // CMake 生成的符号可见性宏（TOPPRA_EXPORT / TOPPRA_NO_EXPORT）


// ─── 日志宏（编译期开关，不启用时完全零开销） ─────────────────────────────────
// 定义 TOPPRA_DEBUG_ON 时启用 DEBUG 级别日志（同时也启用 WARN）
// 仅定义 TOPPRA_WARN_ON 时只启用 WARN 级别日志
#ifdef TOPPRA_DEBUG_ON
#define TOPPRA_LOG_DEBUG(X) std::cout << "[DEBUG]: " <<  X << std::endl
#else
// 未定义 TOPPRA_DEBUG_ON 时，DEBUG 宏展开为空操作（编译器会完全消除）
#define TOPPRA_LOG_DEBUG(X) ((void)0)
#endif

#if defined(TOPPRA_DEBUG_ON) || defined(TOPPRA_WARN_ON)
#define TOPPRA_LOG_WARN(X) std::cout << "[WARN]: " <<  X << std::endl
#else
#define TOPPRA_LOG_WARN(X) ((void)0)
#endif

// 消除"未使用变量"编译警告的辅助宏
#define TOPPRA_UNUSED(x) (void)(x)

// ─── 全局数值容差常量 ─────────────────────────────────────────────────────────
// 判断某量是否"趋近于零"（如路径导数为零时的特殊处理）
#define TOPPRA_NEARLY_ZERO 1e-8
// 相对容差：用于约束违反的相对判断，例如 |violation| / |value| < REL_TOL 视为满足
#define TOPPRA_REL_TOL 1e-6
// 绝对容差：用于约束违反的绝对判断，例如 |violation| < ABS_TOL 视为满足
#define TOPPRA_ABS_TOL 1e-8


/// TOPPRA 主命名空间
namespace toppra {

  // ─── 标量类型 ────────────────────────────────────────────────────────────────
  /// 全项目统一使用 double 作为浮点标量类型
  typedef double value_type;

  /// 正无穷大常量（用于表示"无上界"或"无下界"）
  constexpr value_type infty = std::numeric_limits<value_type>::infinity();

  // ─── Eigen 矩阵/向量别名 ──────────────────────────────────────────────────────
  /// 动态大小列向量（N×1），用于表示关节位置、速度等
  typedef Eigen::Matrix<value_type, Eigen::Dynamic, 1> Vector;
  /// 动态大小矩阵（M×N），用于约束矩阵 F、系数矩阵等
  typedef Eigen::Matrix<value_type, Eigen::Dynamic, Eigen::Dynamic> Matrix;

  /// Vector 的动态数组。
  /// 必须使用 Eigen::aligned_allocator，确保 SSE/AVX 对齐（否则在某些平台上会崩溃）
  typedef std::vector<Vector, Eigen::aligned_allocator<Vector> > Vectors;
  /// Matrix 的动态数组，同理需要对齐分配器
  typedef std::vector<Matrix, Eigen::aligned_allocator<Matrix> > Matrices;

  // ─── 矩阵序列化辅助类型（用于 msgpack 序列化） ──────────────────────────────
  /// 单个矩阵的原始数据表示：(行数, 列数, 按列优先存储的数据)
  typedef std::tuple<Eigen::Index, Eigen::Index, std::vector<value_type>> MatrixData;
  /// MatrixData 的数组，用于批量序列化多段路径系数
  typedef std::vector<MatrixData> MatricesData;

  // ─── 区间类型 ────────────────────────────────────────────────────────────────
  /// 表示变量 [下界, 上界] 的 1×2 行向量。
  /// 使用方式：bound[0] = 下界，bound[1] = 上界
  typedef Eigen::Matrix<value_type, 1, 2> Bound;
  /// Bound 的动态数组（每个网格点一个 Bound），同样需要对齐分配器
  typedef std::vector<Bound, Eigen::aligned_allocator<Bound> > Bounds;

  // ─── 前向声明与智能指针别名 ──────────────────────────────────────────────────
  // 前向声明避免循环包含；用户通过智能指针持有这些对象

  class LinearConstraint;
  /// LinearConstraint 的共享指针（所有约束对象通过此指针传递）
  typedef std::shared_ptr<LinearConstraint> LinearConstraintPtr;
  /// LinearConstraintPtr 的数组（传给算法的约束列表）
  typedef std::vector<LinearConstraintPtr> LinearConstraintPtrs;

  /// 具体约束类型的前向声明（实现在各自的子头文件中）
  namespace constraint {
    class LinearJointVelocity;      ///< 关节速度约束
    class LinearJointAcceleration;  ///< 关节加速度约束
    class JointTorque;              ///< 关节力矩约束（需逆动力学）
  } // namespace constraint

  class Solver;
  /// Solver 的共享指针（可在运行时替换不同求解器后端）
  typedef std::shared_ptr<Solver> SolverPtr;
  namespace solver {
    class qpOASESWrapper; ///< qpOASES QP 求解器封装（编译时可选）
  } // namespace solver

  class GeometricPath;
  /// GeometricPath 的共享指针（路径对象通过此指针传递）
  typedef std::shared_ptr<GeometricPath> GeometricPathPtr;

  class PathParametrizationAlgorithm;
  /// PathParametrizationAlgorithm 的共享指针
  typedef std::shared_ptr<PathParametrizationAlgorithm> PathParametrizationAlgorithmPtr;

} // namespace toppra

#endif
