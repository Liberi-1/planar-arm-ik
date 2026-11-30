# planar-arm-ik

平面串联臂逆运动学求解器 · 2D Planar Manipulator Inverse Kinematics (Python/NumPy)

纯 NumPy 实现的平面机器人臂逆解核心算法，支持任意杆数，含 LS / DLS 两种求解器对比、
任务空间与关节空间双层速度饱和、按最大奇异值归一化的自适应阻尼。
所有函数均通过与数值微分、numpy 参考实现交叉对拍验证。

## 特性

- **正运动学与雅可比矩阵**：手写偏导公式，与中心差分数值微分误差 < 1e-6
- **双求解器**：最小二乘（LS）与阻尼最小二乘（DLS），SVD 框架实现
- **双层速度饱和**：任务空间线速度上限 `v_max` + 关节空间角速度上限 `w_max`
- **自适应阻尼**：`λ = k · σ_max` 逐帧归一化，与臂长、位形无关，滑块物理意义恒定
- **纯函数设计**：无全局状态，每个函数可独立单元测试

## 数学背景

平面臂（杆长 $l_i$，关节角 $\theta_i$，累计角 $\varphi_j=\sum_{k\le j}\theta_k$）：

**正运动学**
$$x = \sum_j l_j\cos\varphi_j, \qquad y = \sum_j l_j\sin\varphi_j$$

**雅可比矩阵**（第 i 列）
$$\frac{\partial x}{\partial\theta_i} = -\sum_{j\ge i} l_j\sin\varphi_j, \qquad \frac{\partial y}{\partial\theta_i} = +\sum_{j\ge i} l_j\cos\varphi_j$$

**逆微分运动学**（$e$ 为位移误差，$v$ 为饱和后的末端速度）
- LS（最小二乘）：$\omega = J^{T}(JJ^{T})^{-1}v$
- DLS（阻尼最小二乘）：$\omega = J^{T}(JJ^{T}+\lambda^2 I)^{-1}v$，SVD 形式因子为 $s/(s^2+\lambda^2)$

## License

MIT
