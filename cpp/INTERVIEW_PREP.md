# TOPPRA C++ 面试准备材料

> 版本：0.6.2 | 定位：机器人运动规划库 | 面试方向：C++工程 / 机器人算法 / 运动规划

---

## 目录

1. [一句话介绍这个项目](#1-一句话介绍这个项目)
2. [核心问题：为什么用变量代换？](#2-核心问题为什么用变量代换)
3. [算法整体流程（必背）](#3-算法整体流程必背)
4. [架构设计与分层职责](#4-架构设计与分层职责)
5. [关键数据结构](#5-关键数据结构)
6. [六大模块逐一解析](#6-六大模块逐一解析)
   - [模块1：基础类型层](#模块1基础类型层-topprahpp)
   - [模块2：几何路径层](#模块2几何路径层)
   - [模块3：约束层](#模块3约束层)
   - [模块4：求解器层（Seidel LP）](#模块4求解器层seidel-lp)
   - [模块5：算法层（双遍扫描）](#模块5算法层双遍扫描)
   - [模块6：参数化输出层](#模块6参数化输出层)
7. [高频面试问题与标准答案](#7-高频面试问题与标准答案)
8. [C++ 工程细节考点](#8-c-工程细节考点)
9. [完整调用链（端到端）](#9-完整调用链端到端)
10. [性能优化手段总结](#10-性能优化手段总结)

---

## 1. 一句话介绍这个项目

**TOPPRA**（Time-Optimal Path Parametrization via Reachability Analysis）是一个**机器人轨迹优化库**：

> 给定一条几何路径 `q(s)`（与时间无关的空间曲线）和若干物理约束（关节速度/加速度/力矩上下界），求最优时间函数 `s(t)`，使机器人沿该路径运动的**总时间最短**。

核心贡献：通过**变量代换 + 可达性分析**，将非凸的时间最优控制问题转化为路径域上的**凸线性规划序列**，保证在多项式时间内找到全局最优解。

---

## 2. 核心问题：为什么用变量代换？

### 原始问题的困难

直接在时间域 `t` 上求最优 `s(t)` 有两个根本困难：
1. 路径速度 `ṡ` 接近零时，运动学方程数值发散（分母趋零）
2. 原始问题非凸，梯度法可能陷入局部最优

### 变量代换（核心洞察）

令：
```
x_i = ṡ_i²    （路径速度的平方，状态变量）
u_i = s̈_i     （路径加速度，控制变量）
```

由运动学关系 `ṡ_{i+1}² = ṡ_i² + 2 * Δs_i * s̈_i`，得到**线性**状态转移方程：

```
x_{i+1} = x_i + 2 * Δ_i * u_i       ← 关键：这是一个线性等式！
```

其中 `Δ_i = s_{i+1} - s_i` 是网格间距（已知常数）。

### 为什么可以保证全局最优？

- 状态转移方程线性 → 约束集合凸
- 目标（最大化 `x`）线性 → 目标函数凸
- 凸线性规划 → 多项式时间可解，且全局最优

### 关节加速度的链式法则展开

```
q̇  = q'(s) * ṡ
q̈  = q''(s) * ṡ² + q'(s) * s̈
   = q''(s) * x  + q'(s) * u        ← 对 (u, x) 是线性的！
```

这使所有物理约束都可以写成 `a_i * u + b_i * x + c_i ≤ 0` 的线性形式。

---

## 3. 算法整体流程（必背）

```
输入：几何路径 q(s)，物理约束列表，起/终点速度

Step 0 - 离散化
  将路径 [s_0, s_N] 均匀（或自适应）划分为 N+1 个网格点

Step 1 - 后向传播（Backward Pass）：计算可控集
  K_N = [vel_end², vel_end²]            // 终点速度固定
  for i = N-1 downto 0:
    K_i = max { x_i | ∃u: x_i+2Δ_i*u ∈ K_{i+1}, 且 (u,x_i) 满足约束 }
    // 每步求解两个 2D LP（最大化/最小化 x_i），O(nC) 期望复杂度

Step 2 - 前向传播（Forward Pass）：贪心最优
  x_0 = vel_start²
  for i = 0 to N-1:
    x_{i+1}* = max { x_i + 2Δ_i*u | (u,x_i) 可行, x_{i+1} ∈ K_{i+1} }
    // 贪心最大化每步速度 = 全局最小化时间（因凸性保证等价）

Step 3 - 参数化（Parametrizer）
  将 {x_i*} 转换为时域轨迹 q(t), q̇(t), q̈(t)

输出：最优时域轨迹
```

**时间复杂度**：`O(N * nC)`，其中 `N` 为网格点数，`nC` 为约束数量。

---

## 4. 架构设计与分层职责

```
┌─────────────────────────────────────────────────────────┐
│              algorithm::TOPPRA  （用户入口）              │
│  computePathParametrization(vel_start, vel_end)          │
└──────────┬─────────────────┬────────────────────────────┘
           │ 依赖             │                │
           ▼                  ▼                ▼
  ┌──────────────┐  ┌──────────────┐  ┌──────────────┐
  │ GeometricPath│  │LinearConstraint│  │   Solver     │
  │  几何路径    │  │   物理约束    │  │  LP 求解器   │
  │  q(s), q'(s) │  │  a,b,c,F,g   │  │  Seidel      │
  └──────────────┘  └──────────────┘  └──────────────┘
                          │ 输出 ParametrizationData
                          ▼
              ┌────────────────────────┐
              │      Parametrizer      │
              │  ConstAccel / Spline   │
              │  q(t), q̇(t), q̈(t)   │
              └────────────────────────┘
```

| 层 | 职责 | 关键类 | 接口方法 |
|---|---|---|---|
| 路径层 | 描述空间曲线（与时间无关） | `PiecewisePolyPath` | `eval_single(s, order)` |
| 约束层 | 物理限制 → 标准 LP 形式 | `LinearJointAcceleration` | `computeParams(...)` |
| 求解器层 | 每步求解小规模 2D LP | `Seidel` | `solveStagewiseOptim(...)` |
| 算法层 | 组织双遍扫描 | `TOPPRA` | `computePathParametrization(...)` |
| 参数化层 | 速度序列 → 时域轨迹 | `ConstAccel`, `Spline` | `eval(times, order)` |

---

## 5. 关键数据结构

### 约束参数结构（`solver.hpp`）

```cpp
struct LinearConstraintParams {
  int     cid;       // 约束在列表中的索引（调试用）
  Vectors a, b, c;   // 每网格点一组：a[i]*u + b[i]*x + c[i] = v
  Matrices F;        // 线性不等式矩阵：F*v ≤ g
  Vectors g;         // 线性不等式右端向量
};

struct BoxConstraintParams {
  int    cid;         // 约束索引
  Bounds u, x;        // u 和 x 的盒约束：[lower, upper]
};
```

### Seidel 求解器的增广约束矩阵

```cpp
// 每个网格点 i 的增广约束矩阵 m_A[i]，形状 (nC, 3)
// 每行 = [F*a_i, F*b_i, F*c_i - g_i]，对应约束：
//   (F*a_i)*u + (F*b_i)*x + (F*c_i - g_i) ≤ 0
// 增广形式：A * [u, x, 1]^T ≤ 0

MatricesX3 m_A;     // 线性约束的增广矩阵
MatrixX2 m_low;     // 盒约束下界，形状 (N+1, 2)，[:,0]=u_low, [:,1]=x_low
MatrixX2 m_high;    // 盒约束上界，形状 (N+1, 2)
```

### LP 求解结果

```cpp
struct LpSol1d {
  bool       feasible;  // 是否可行
  value_type optvar;    // 最优解 x*
  int        active_c;  // 激活约束索引（-1=下界, -2=上界, ≥0=线性约束）
};

struct LpSol {
  bool               feasible;   // 是否可行
  value_type         optval;     // 最优目标值
  Vector2            optvar;     // 最优解 [u*, x*]
  std::array<int, 2> active_c;   // 两个激活约束（2D LP 最优解恰好激活 2 个）
};
```

---

## 6. 六大模块逐一解析

### 模块1：基础类型层 (`toppra.hpp`)

```cpp
// 全项目统一使用 double
typedef double value_type;

// Eigen 动态矩阵/向量
typedef Eigen::Matrix<value_type, Eigen::Dynamic, 1>              Vector;
typedef Eigen::Matrix<value_type, Eigen::Dynamic, Eigen::Dynamic> Matrix;
typedef Eigen::Matrix<value_type, 1, 2>                           Bound;  // [lb, ub]

// 关键：存 Eigen 类型的 std::vector 必须用对齐分配器，否则 SSE/AVX 指令段错误
typedef std::vector<Vector, Eigen::aligned_allocator<Vector>> Vectors;
typedef std::vector<Matrix, Eigen::aligned_allocator<Matrix>> Matrices;

// 数值阈值
#define TOPPRA_NEARLY_ZERO 1e-8   // "接近零"判断
#define TOPPRA_REL_TOL     1e-6   // 相对容差
#define TOPPRA_ABS_TOL     1e-8   // 绝对容差

// 日志宏（编译期开关，零运行时开销）
#ifdef TOPPRA_DEBUG_ON
#define TOPPRA_LOG_DEBUG(X) std::cout << "[DEBUG]: " << X << std::endl
#else
#define TOPPRA_LOG_DEBUG(X) ((void)0)
#endif
```

**面试考点**：
- `Eigen::aligned_allocator` 的作用：Eigen 的固定大小矩阵（如 `Vector4d`）需要 16/32 字节对齐，标准 `std::allocator` 不保证，`aligned_allocator` 确保正确对齐
- `Bound` 用 `1×2` 行向量而非 `std::pair`：可直接参与 Eigen 运算

---

### 模块2：几何路径层

#### GeometricPath 抽象基类

```cpp
class GeometricPath {
 public:
  // 子类必须实现：在路径参数 s 处求第 order 阶导数
  virtual Vector eval_single(value_type s, int order = 0) const = 0;
  virtual Bound pathInterval() const = 0;

  // 有默认实现（逐点调用 eval_single，子类可重写优化）
  virtual Vectors eval(const Vector& positions, int order = 0) const;

  // 自适应网格生成（两阶段：误差控制 + 保证最小点数）
  Vector proposeGridpoints(...) const;

 protected:
  int m_configSize;  // 配置空间维度（SE(3)时=7，欧氏空间时=ndofs）
  int m_dof;         // 速度空间维度（永远等于关节数）
};
```

#### PiecewisePolyPath（唯一内置实现）

**多项式存储约定**（降幂，与 `scipy.interpolate.PPoly` 一致）：

```
第 i 段：q_j(s) = c[0,j]*(s-t_i)^3 + c[1,j]*(s-t_i)^2 + c[2,j]*(s-t_i) + c[3,j]
系数矩阵 m_coefficients[i] 形状 (4, ndofs)：
  行 0 → 三次项系数（最高次）
  行 3 → 常数项（q(t_i) = 位置插值值）
```

**预计算导数系数**（用空间换时间）：
```cpp
void computeDerivativesCoefficients() {
  for each segment:
    m_coefficients_1[i] = differentiateCoefficients(m_coefficients[i]);
    m_coefficients_2[i] = differentiateCoefficients(m_coefficients_1[i]);
}
// eval() 直接用预计算系数，无需每次微分
```

**三次样条构造**（C² 连续）：

```
已知 N+1 控制点 {(t_i, q_i)}，构造 N 段三次多项式：
  设 m_i = 节点处的二阶导数
  C² 连续条件给出三对角方程组 A*m = B：
    h_{i-1}*m_{i-1} + 2(h_{i-1}+h_i)*m_i + h_i*m_{i+1} = 3(Δq_i/h_i - Δq_{i-1}/h_{i-1})
  其中 h_i = t_{i+1} - t_i，Δq_i = q_{i+1} - q_i
  
  边界条件选项：
    Clamped  → 指定端点一阶导数（v=0 表示从静止出发/停止）
    Natural  → 端点二阶导数为零（q''(t_0) = q''(t_N) = 0）
```

**Hermite 样条**（C¹ 连续，逐段计算）：

```cpp
// 给定位置 {q_i} 和速度 {v_i}，逐段解四元方程组：
// p(t_i) = q_i, p'(t_i) = v_i, p(t_{i+1}) = q_{i+1}, p'(t_{i+1}) = v_{i+1}
c.row(3) = q_i;          // 常数项
c.row(2) = v_i;          // 一次项 = 起点速度
c.row(0) = (v_{i+1}*Δt - 2*Δq + v_i*Δt + 2*q_i) / Δt³;
c.row(1) = (v_{i+1} - v_i - 3*c[0]*Δt²) / (2*Δt);
```

---

### 模块3：约束层

#### 标准约束形式（所有约束必须转化为此形式）

```
a_i * u + b_i * x + c_i = v      （辅助变量 v，维度 m）
F_i * v ≤ g_i                    （线性不等式，k 个）
x_lb ≤ x ≤ x_ub                  （盒约束）
u_lb ≤ u ≤ u_ub                  （盒约束）
```

#### 离散化方案对比

| 方案 | 约束检查位置 | 变量数量 | 精度 | 默认 |
|---|---|---|---|---|
| **Collocation** | 仅在网格点 i | nC | 低 | 否 |
| **Interpolation** | 网格点 i 和 i+1 | 2×nC | 高 | **是** |

Interpolation 的核心思想：用动态修正项将 i+1 处的约束"投影"到 i 处检查：

```
a_intp[i].tail(m) = a_col[i+1] + 2*Δ_i * b_col[i+1]
// 含义：x_{i+1} = x_i + 2Δ*u，所以检查 i+1 处约束时需代入此关系
```

#### 四种约束类型实现

**1. LinearJointVelocity（关节速度约束）→ 纯盒约束**

```cpp
// q̇_k = q'_k(s) * ṡ ≤ v_max_k
// → x ≤ (v_max_k / q'_k)²  （当 q'_k > 0 时）
// → x ≥ (v_max_k / q'_k)²  （当 q'_k < 0 时，除以负数翻转不等式）
// 无线性不等式（k=0），只有 x 的盒约束
```

**2. LinearJointAcceleration（关节加速度约束）→ 线性不等式**

```cpp
// q̈ = q''(s)*x + q'(s)*u ≤ a_max
// a_i = q'(s_i)   （u 的系数 = 路径一阶导，切向加速度）
// b_i = q''(s_i)  （x 的系数 = 路径二阶导，向心加速度）
// c_i = 0
// F = [I; -I]  →  Fv ≤ g 等价于  a_lower ≤ v ≤ a_upper
```

**3. JointTorque（关节力矩约束）→ 逆动力学**

```cpp
// τ = M(q)*q̈ + C(q,q̇)*q̇ + g(q)
//   = M(q)*(q''*x + q'*u) + C(q,q'*ṡ)*(q'*ṡ) + g(q)
//   = [M*q']*u + [M*q'' + C*q'²]*x + [g]
// 三次 ID 调用分解：
//   c_i = ID(q, 0, 0)           → 重力 g(q)
//   a_i = ID(q, 0, vel) - c_i  → 惯性项 M(q)*vel（vel=q'(s_i)）
//   b_i = ID(q, qdot, qddot) - a_i - c_i → 科里奥利项
```

**4. CartesianVelocityNorm（笛卡尔速度范数约束）→ 纯 x 约束**

```cpp
// ||v_ee||²_S = ṡ² * (J*q')^T * S * (J*q') ≤ limit²
// a_i = 0（不依赖 u）
// b_i = v^T * S * v  （v = J(q)*q'(s_i)，6D 速度旋量）
// 约束：b_i * x ≤ limit
```

---

### 模块4：求解器层（Seidel LP）

#### 为什么用 Seidel 算法？

TOPPRA 的 LP 具有特殊结构：**仅 2 个优化变量**（u 和 x），但约束数量 `nC = O(n_joints)`。

对于固定维度 d=2 的 LP，Seidel 算法在随机约束排序下的**期望复杂度为 O(nC)**（vs 通用 LP 的多项式复杂度）。

#### Seidel 1D LP（`solve_lp1d`）

```
问题：max v[0]*x + v[1]
      s.t. A * [x, 1]^T ≤ 0
      
算法（O(n) 扫描）：
  初始化：x ∈ (-∞, +∞)
  for each row i in A:
    if A[i,0] > 0:  x ≤ -A[i,1]/A[i,0]  （收紧上界）
    if A[i,0] < 0:  x ≥ -A[i,1]/A[i,0]  （收紧下界）
    if A[i,0] = 0:  若 A[i,1] > 0 则不可行
  
  可行性：检查 cur_min ≤ cur_max
  最优解：v[0]>0 → 取上界；v[0]<0 → 取下界
```

数值容差：
- `TINY = 1e-10`：分母保护（避免除以极小数）
- `REL_TOLERANCE = 1e-10`：若 `b >> |a|`，判定约束本质不可行
- `ABS_TOLERANCE = 1e-13`：近似零的约束视为数值噪声忽略

#### Seidel 2D LP（`solve_lp2d`）

```
问题：max v^T * [u, x]
      s.t. A * [u, x, 1]^T ≤ 0
           low ≤ [u, x] ≤ high

Seidel 增量算法：
1. 初始解：仅考虑盒约束，取目标方向的极值角点
   (v[0]>0 ? high[0] : low[0], v[1]>0 ? high[1] : low[1])

2. 逐一处理线性约束 i：
   if 当前解违反约束 i:
     a. 将所有前 i 个约束投影到约束 i 所定义的直线上（降维到 1D）
     b. 在该直线上求解 1D LP（调用 solve_lp1d）
     c. 更新当前最优解为 1D LP 的解在 2D 空间的反映射

关键：投影时约束 j 在直线 A[i]*[u,x,1]=0 上的形式：
  对直线方程 a*u + b*x + c = 0（若 a≠0）：u = (-b*x - c)/a
  代入约束 j：a_j*u + b_j*x + c_j ≤ 0
    → (b_j - a_j*b/a)*x + (c_j - a_j*c/a) ≤ 0
    → 新的 1D 约束系数
```

#### 热启动（Hot-Start）机制

```cpp
// 关键洞察：相邻网格点 i 和 i+1 的最优激活约束集高度相似
// 将上一步的激活约束排到最前面优先检查，大幅减少平均迭代次数

m_active_c_up/down[0/1]   // 存储上一步的 2 个激活约束索引
// 下次调用时重排 m_A_ordered，将激活约束移至首位
```

---

### 模块5：算法层（双遍扫描）

#### 后向传播实现（`algorithm.cpp`）

```cpp
ReturnCode PathParametrizationAlgorithm::computeControllableSets(const Bound& vel_ends) {
  // 终点可控集固定为 [vel_end², vel_end²]
  m_data.controllable_sets.row(m_N) << vel_ends[0]*vel_ends[0], vel_ends[1]*vel_ends[1];

  // 后向迭代
  // 注意：i 是 size_t（无符号），i-- 在 i=0 时变为 (size_t)-1 = 最大值
  // 因此 i != (size_t)-1 等价于 "i 从 N-1 一直减到 0 后退出"
  for (std::size_t i = m_N - 1; i != (std::size_t)-1; i--) {
    // 附加动态约束：x_{i+1} ∈ K_{i+1}
    // 即：x_i + 2*Δ_i*u ∈ [x_min_{i+1}, x_max_{i+1}]
    // 转换为：u ≤ (x_max_{i+1} - x_i) / (2*Δ_i)
    //         u ≥ (x_min_{i+1} - x_i) / (2*Δ_i)
    
    // 求解上界：max x_i
    //   g_upper = [1e-9, -1]  等价于最大化 x（求 max -x 的最小值）
    solver->solveStagewiseOptim(i, H, g_upper, x_bound, x_next_bound, solution_upper);
    
    // 求解下界：min x_i
    //   g_lower = [-1e-9, 1]  等价于最小化 x
    solver->solveStagewiseOptim(i, H, g_lower, x_bound, x_next_bound, solution_lower);
    
    m_data.controllable_sets(i, 0) = solution_lower[1];  // x 的最小值
    m_data.controllable_sets(i, 1) = solution_upper[1];  // x 的最大值
  }
}
```

#### 前向传播实现（`algorithm/toppra.cpp`）

```cpp
ReturnCode TOPPRA::computeForwardPass(value_type vel_start) {
  m_data.parametrization[0] = vel_start * vel_start;  // x_0 = ṡ_0²

  for (std::size_t i = 0; i < m_N; i++) {
    // 目标：max x_{i+1} = max (x_i + 2*Δ_i*u)
    // 等价于 min -(x_i + 2*Δ_i*u) = min [-2Δ, -1] * [u, x]
    // 所以 g_upper = [-2*delta_i, -1]（注意符号：Seidel 求最小化）
    
    Vector g_upper(2), g_lower(2);
    g_upper << -2 * delta, -1;   // 最大化 x_{i+1}
    g_lower <<  2 * delta,  1;   // 最小化 x_{i+1}（用于检查可行性）
    
    // x_next 的盒约束由可控集确定（确保能到达终点）
    Bound x_next_bound;
    x_next_bound << m_data.controllable_sets(i+1, 0),
                    m_data.controllable_sets(i+1, 1);
    
    // 求解
    solver->solveStagewiseOptim(i, H, g_upper, x_bound, x_next_bound, solution);
    
    // 夹紧：确保结果严格在可控集内（数值误差修正）
    m_data.parametrization[i+1] =
      std::min(std::max(x_i + 2*delta*u, x_next_bound[0]), x_next_bound[1]);
  }
}
```

---

### 模块6：参数化输出层

#### ConstAccel（分段常加速度，严格遵循最优速度）

```
数学：在段 [s_i, s_{i+1}] 内，假设 s̈ = u_i = 常数
  u_i = (ṡ_{i+1}² - ṡ_i²) / (2 * Δs_i)      ← 由 v² = v₀² + 2aΔx 推导
  Δt_i = 2 * Δs_i / (ṡ_i + ṡ_{i+1})           ← 距离 / 平均速度
  ṡ(t) = ṡ_i + u_i * dt
  s(t) = s_i + ṡ_i*dt + 0.5*u_i*dt²

关节轨迹（链式法则）：
  q(t)  = q(s(t))
  q̇(t)  = q'(s) * ṡ(t)                        ← order=1
  q̈(t)  = q''(s) * ṡ(t)² + q'(s) * s̈(t)      ← order=2，包含曲率项
```

#### Spline（三次样条，C² 平滑但近似）

```
流程：
1. 用平均速度法估计时间网格：Δt_i ≈ 2*Δs_i / (ṡ_i + ṡ_{i+1})
2. 去除 Δt_i ≈ 0 的退化点（防止样条奇异）
3. 计算端点速度边界条件：
   q̇(t=0) = q'(s_0) * ṡ_0，  q̇(t=T) = q'(s_N) * ṡ_N
4. 以 {(t_i, q(s_i))} 和速度边界条件构造时域三次样条
5. 关键：m_path 被替换为时域样条，eval(t, order) 直接在时域上求值
```

**ConstAccel vs Spline 对比**：

| 特性 | ConstAccel | Spline |
|---|---|---|
| 连续性 | C⁰（加速度段间不连续） | C²（加速度平滑） |
| 是否满足约束 | 严格满足 | 近似满足（拟合误差） |
| 计算成本 | 低 | 稍高（求解三对角方程组） |
| 实际应用 | 精度要求高时 | 控制器跟踪要求平滑时 |

---

## 7. 高频面试问题与标准答案

### Q1：TOPPRA 的核心创新是什么？

**A**：三点核心创新：
1. **变量代换**：`x = ṡ²` 将非线性运动学约束线性化，得到线性状态转移方程 `x_{i+1} = x_i + 2Δ_i*u_i`
2. **可达性分析**：通过后向传播预先计算每个网格点处的"可控集"（满足约束且能到达终点的 x 范围），保证前向贪心策略的全局最优性
3. **内置 2D LP 求解器**：针对 TOPPRA 的特殊结构（仅 2 个变量），使用 Seidel 算法将每步求解的期望复杂度降至 `O(nC)`

### Q2：为什么 Seidel 算法适合 TOPPRA？

**A**：TOPPRA 每步 LP 的维度固定为 2（变量 u 和 x），但约束数量 nC 可以是几十到几百。Seidel 算法对于 **d 维固定、约束数量 nC 可变**的 LP，在随机约束排序下期望复杂度为 `O(nC)`（每新增约束时以概率 d/i 触发降维子问题）。相比通用 LP 求解器（如 simplex 的最坏 O(2^d) 或 interior point 的 O(n^3)），Seidel 在此场景下显著更快。额外优势：热启动机制利用相邻步的激活约束复用，进一步加速。

### Q3：Interpolation 离散化比 Collocation 好在哪里？

**A**：Collocation 只在网格点 i 处检查约束，而 Interpolation 同时在 i 和 i+1 处检查。因为约束在两端点都满足，段内违反约束的可能性更小（网格较稀时尤为明显）。代价是每步 LP 的约束数量翻倍（从 `nC` 到 `2nC`），但 Seidel 的期望复杂度仍是 `O(nC)`，实际耗时增加不超过 2 倍。对于关节加速度约束，Interpolation 通过动态修正项将 i+1 处的约束等效投影到 i 处，数学上更严格。

### Q4：PiecewisePolyPath 的导数系数为什么要预计算？

**A**：三次样条的求导不需要数值差分，对多项式系数直接解析微分：`[c_0, c_1, c_2, c_3] → [3c_0, 2c_1, c_2, 0]`（降幂表示下，每项系数乘以其次数）。算法过程中每个网格点都需要调用 `eval_single(s, 1)` 和 `eval_single(s, 2)`，若每次重新微分则浪费计算。预计算 `m_coefficients_1` 和 `m_coefficients_2` 在构造时一次性完成，之后 `O(1)` 直接取系数，以 `O(N×d)` 额外内存换取大量运行时计算。

### Q5：unsigned 整数循环倒序迭代的 C++ 陷阱？

**A**：代码中出现了经典的无符号下溢陷阱：

```cpp
for (std::size_t i = m_N - 1; i != (std::size_t)-1; i--) { ... }
```

`std::size_t` 是无符号类型，当 `i=0` 时执行 `i--` 会产生**无符号下溢**，结果变成 `SIZE_MAX`（约 `1.8×10^19`）。条件 `i != (size_t)-1` 就是检查这个哨兵值，一旦出现说明循环已经处理完 `i=0` 这轮，应当退出。**不能**写成 `i >= 0`，因为无符号数永远 ≥ 0，会造成无限循环。这是 C++ 中无符号整数与有符号整数语义差异的典型陷阱。

### Q6：JointTorque 约束为什么需要三次逆动力学调用？

**A**：力矩方程 `τ = M(q)*q̈ + C(q,q̇)*q̇ + g(q)` 的三项需要分别提取：

```
τ = [M*q']*u + [M*q'' + C*(q')²]*x + [g]
     ─────     ────────────────────   ─
      a_i              b_i            c_i
```

逆动力学函数 `ID(q, v, a)` 计算 `M*a + C*v + g`（RNEA 算法），通过三次特殊调用分离三项：
1. `ID(q, 0, 0)` → 纯重力项 `g(q) = c_i`
2. `ID(q, 0, q'(s))` - `c_i` → 惯性项 `M(q)*q'(s) = a_i`（令 v=0 消除 C 项，令 a=q' 提取 M*q'）
3. `ID(q, q'*ṡ, q''*ṡ² + q'*s̈) - a_i*u - c_i` → 科里奥利 + 惯性综合项 `b_i`

这是利用逆动力学算法的线性叠加性质的精巧技巧。

### Q7：Spline 参数化器为何替换 `m_path`？

**A**：ConstAccel 保留原始路径 `q(s)` 并在内部维护 `s(t)` 映射；而 Spline 的目标是构造关于时间 `t` 的平滑样条 `q(t)`，`t` 是直接变量而非中间变量。构造完成后，对外接口 `eval(times, order)` 的语义完全等同于直接对样条求值，无需再经过 `s(t)` 的间接映射。因此将 `m_path` 原地替换为时域样条是最简洁的实现，避免引入额外的指针和分支，符合"最小接口"原则。

### Q8：为什么 `m_initXBound` 上界默认是 100？

**A**：`x = ṡ²`，上界 100 对应路径速度最大约 10 rad/s（或 m/s），覆盖大多数机器人应用场景。硬编码上界的目的是防止某些 LP/QP 求解器（如 ECOS）在 `x` 无上界时出现数值不稳定（无界变量可能导致单纯形法的主元选取出现问题）。理想情况应由每个约束动态确定上界，但这需要求解器层的额外接口，目前作为简化的工程 tradeoff 存在（见代码注释 issue #156）。

---

## 8. C++ 工程细节考点

### 内存对齐（Eigen + STL）

```cpp
// 错误写法：std::vector<Eigen::Matrix4d> 在某些平台上段错误
std::vector<Eigen::Matrix4d> matrices;  // 未对齐！

// 正确写法：使用 Eigen 提供的对齐分配器
std::vector<Eigen::Matrix4d, Eigen::aligned_allocator<Eigen::Matrix4d>> matrices;

// TOPPRA 中统一封装为 Matrices / Vectors / Bounds 类型（见 toppra.hpp）
```

**原因**：x86 的 SSE2 指令要求操作数 16 字节对齐，AVX 要求 32 字节对齐。Eigen 对固定大小矩阵使用 SIMD 指令，若内存未对齐会触发 `SIGBUS` 或 `SIGSEGV`。

### 编译期零开销日志

```cpp
#ifdef TOPPRA_DEBUG_ON
#define TOPPRA_LOG_DEBUG(X) std::cout << "[DEBUG]: " << X << std::endl
#else
#define TOPPRA_LOG_DEBUG(X) ((void)0)  // 完全消失，不产生任何代码
#endif
```

`(void)0` 比空 `{}` 更好：可以抑制编译器对"语句没有效果"的警告，同时在优化后完全消失。

### 模板函数在头文件中实现

`solve_lp1d` 是模板函数，必须在 `.hpp` 中实现（而非 `.cpp`），因为模板函数的实例化发生在调用点，需要完整定义可见。`solve_lp2d` 是普通函数，声明在 `.hpp`，实现在 `.cpp`。

### 工厂方法（`Solver::createDefault`）

```cpp
SolverPtr Solver::createDefault() {
#ifdef BUILD_WITH_qpOASES
  return std::make_shared<solver::qpOASESWrapper>();
#elif BUILD_WITH_GLPK
  return std::make_shared<solver::GLPKWrapper>();
#else
  return std::make_shared<solver::Seidel>();
#endif
}
```

编译时通过 CMake 宏选择实现，运行时无判断开销。Seidel 是无外部依赖的保底选项。优先级：`qpOASES > GLPK > Seidel`。

### `noalias` 优化

```cpp
// 避免 Eigen 为表达式求值创建临时变量
b[i].noalias() = v.transpose() * S_v;
// 等价于：b[i] = (v^T * S) * v，但无中间临时量
```

当左值也出现在右侧表达式时（alias 问题），Eigen 默认创建临时量保证正确性。用 `.noalias()` 显式告知 Eigen 左右无别名，允许直接写入，节省内存分配。

### `std::lower_bound` 用于区间查找

```cpp
// ConstAccel::evalParams 中：在有序数组 m_ts 中找 ts[i] 所属的段
auto ptr = std::lower_bound(m_ts.data() + 1, m_ts.data() + m_ts.size() - 1, ts[i]);
k_grid = ptr - m_ts.data() - 1;
// lower_bound 返回第一个 ≥ ts[i] 的位置
// 减去首指针偏移 1，得到 ts[i] 所在段的起始索引
// 搜索范围不含首尾，保证 k_grid 在 [0, N-2] 内（防止越界）
```

---

## 9. 完整调用链（端到端）

```
用户代码：
  auto algo = TOPPRA({vc_constraint, ac_constraint}, path);
  algo.setN(200);
  algo.computePathParametrization(0.0, 0.0);

───── computePathParametrization ──────────────────────────────────────────────

  [1] initialize()
    ├── 生成网格点（均匀分布或 proposeGridpoints）
    ├── 分配 parametrization/controllable_sets 数组
    └── solver->initialize(constraints, path, gridpoints)
          └── for each constraint:
                constraint->computeParams(path, gridpoints, a, b, c, F, g, u, x)
                  ├── allocateLinearPart()  （分配 a/b/c/F/g 数组）
                  ├── computeParams_impl()  （子类实现，填充约束参数）
                  └── collocationToInterpolate()  （Interpolation 时维度翻倍）
              → 存储到 solver.m_constraintsParams.lin 和 .box
              → 构造增广矩阵 m_A[i]：每行 = [F*a, F*b, F*c-g]
              → 合并盒约束到 m_low[i] / m_high[i]

  [2] computeControllableSets(vel_ends)
    ├── 设置 K_N = [vel_end², vel_end²]
    └── for i = N-1 downto 0:
          solver->solveStagewiseOptim(i, H, g_upper, x, xNext, sol_up)
          solver->solveStagewiseOptim(i, H, g_lower, x, xNext, sol_down)
            └── Seidel::solveStagewiseOptim:
                  ├── 热启动：将上次激活约束排到首位
                  ├── solve_lp2d(v, A_ordered, low, high, A_1d)
                  │     ├── 初始角点解
                  │     └── for each constraint:
                  │           if violated: 投影到约束直线，调用 solve_lp1d
                  └── 更新 m_active_c_up/down（热启动缓存）
          → 存储 K_i = [sol_down[1], sol_up[1]]

  [3] computeForwardPass(vel_start)  ← TOPPRA 子类实现
    ├── x_0 = vel_start²
    └── for i = 0 to N-1:
          solver->solveStagewiseOptim(i, H, g_upper, x_bound, x_next_bound, sol)
          → x_{i+1}* = clamp(x_i + 2Δ_i*u*, K_{i+1})

  返回 ParametrizationData { gridpoints, parametrization, controllable_sets }

用户代码：
  auto data = algo.getParameterizationData();
  ConstAccel traj(path, data.gridpoints, data.parametrization);
  auto q_at_t = traj.eval(time_vector, 0);   // 位置
  auto qd_at_t = traj.eval(time_vector, 1);  // 速度
  auto qdd_at_t = traj.eval(time_vector, 2); // 加速度
```

---

## 10. 性能优化手段总结

| 优化手段 | 位置 | 效果 |
|---|---|---|
| **Seidel 2D LP**（O(n) 期望） | `seidel-internal.hpp` | 每步 LP 期望 O(nC)，远优于通用求解器 |
| **热启动（Hot-Start）** | `Seidel::solveStagewiseOptim` | 利用相邻步激活约束相似性，减少迭代 |
| **预计算导数系数** | `PiecewisePolyPath::computeDerivativesCoefficients` | 构造期 O(N)，求值期 O(1) |
| **预计算增广约束矩阵** | `Seidel::initialize` | F*a/b/c 只计算一次，每步直接使用 |
| **constantF 优化** | `LinearConstraint::constantF` | F/g 不随网格点变化时只存一份（节省 N 倍内存） |
| **编译期日志开关** | `TOPPRA_LOG_DEBUG` 宏 | Release 时完全零开销 |
| **`noalias` 优化** | 约束计算中 | 避免 Eigen 不必要的临时量 |
| **std::list 的 O(1) 插入** | `proposeGridpoints` | 网格自适应细化时频繁中间插入 |
| **Eigen 对齐分配器** | `Vectors/Matrices/Bounds` | 允许 SIMD 指令加速矩阵运算 |
| **二分查找段索引** | `findSegmentIndex` | O(log N) 查找所属多项式段 |

---

## 附录：关键数学符号速查

| 符号 | 含义 | 代码变量 |
|---|---|---|
| `s` | 路径参数（标量） | `gridpoints[i]` |
| `ṡ` | 路径速度 `ds/dt` | `m_vs[i]` |
| `x_i = ṡ_i²` | 路径速度平方（状态变量） | `parametrization[i]` |
| `u_i = s̈_i` | 路径加速度（控制变量） | `m_us[i]`（ConstAccel） |
| `Δ_i` | 网格间距 `s_{i+1} - s_i` | `m_deltas[i]` |
| `q'(s)` | 路径一阶导 `dq/ds` | `path.eval_single(s, 1)` |
| `q''(s)` | 路径二阶导 `d²q/ds²` | `path.eval_single(s, 2)` |
| `K_i` | 可控集 `[x_min, x_max]` | `controllable_sets.row(i)` |
| `nC` | 单步约束数量 | `m_A[i].rows()` |
| `N` | 网格段数 | `m_N` |
