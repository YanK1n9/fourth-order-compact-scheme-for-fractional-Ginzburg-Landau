clear; clc; close all;
tic;
% 二维空间分数阶复 Ginzburg-Landau 方程的四阶紧致 BDF2-θ ADI 格式
%   u_t - (ν+iη)(∂^α_x + ∂^β_y)u + (κ+iζ)|u|^2 u - γu = f,  (x,y) ∈ (-1,1)^2, t ∈ (0,T]
% 制造解 u = (1-x^2)^4 (1-y^2)^4 e^{it}；源项 f 用 (1-x^2)^4 的 Riesz 导数闭式 (Dyda 2012)。
%
% 注意：u 在边界上为零，但其分数阶导数不为零，所以 f 在边界上不为零。紧致算子 A_h
% 作用于 f 时必须使用边界节点上的 f 值（见 A_full）；只用内点会在边界附近留下 O(1)
% 的截断误差，空间阶降到约 1.5。

%% ==================== 参数设置 ====================
alpha = 1.5; beta = 1.5;          % 分数阶阶数，1 < α, β < 2
nu = 1; eta = 1;                   % (ν + iη)
kappa = 1; zeta = 2;               % (κ + iζ)
gam = 3;                           % γ
theta = 0;                         % BDF2-θ (0 为标准 BDF2)
p = 4;                             % 精确解中的指数 (1-x^2)^p

h = 1/64;                          % 空间步长
x = (-1 : h : 1).';
y = (-1 : h : 1).';
N = length(x) - 1;                 % 区间数
M = N - 1;                         % 每个方向的内点数

T_final = 1;
dt = 1/20;                         % 时间步长
K = round(T_final / dt);
t = linspace(0, T_final, K+1);

w0 = (3 - 2*theta)/2;              % BDF2-θ 系数
c_complex = nu + 1i*eta;           % 线性项系数
d_complex = kappa + 1i*zeta;       % 非线性项系数

%% ==================== 构造离散矩阵 ====================
% 分数阶差分矩阵 Bx, By (稠密对称 Toeplitz)
Bx = -h^(-alpha) * toeplitz(gk_weights(alpha, M));
By = -h^(-beta)  * toeplitz(gk_weights(beta,  M));
% 紧致算子矩阵 Ax, Ay (三对角)
e1 = ones(M-1, 1);
Ax = (1 - alpha/12) * eye(M) + alpha/24 * (diag(e1, -1) + diag(e1, 1));
Ay = (1 - beta/12)  * eye(M) + beta/24  * (diag(e1, -1) + diag(e1, 1));

% U(i,j) ≈ u(x_i, y_j)：x 方向算子左乘，y 方向算子右乘
A_op = @(U) Ax * U * Ay;
Lambda_op = @(U) Bx * U * Ay + Ax * U * By;
N_op = @(U) (gam - d_complex * abs(U).^2) .* U;

%% ==================== 精确解与源项 ====================
phx = (1 - x.^2).^p;   phy = (1 - y.^2).^p;          % 全网格（含边界）
rx = riesz_bump(x, alpha, p);   ry = riesz_bump(y, beta, p);
S = phx * phy.';                                     % 空间部分
L = rx * phy.' + phx * ry.';                         % ∂^α_x + ∂^β_y 作用于 S
exact_full = @(tt) S * exp(1i*tt);
% 源项在全网格（含边界）上的值
f_full = @(tt) 1i*exact_full(tt) - c_complex * L * exp(1i*tt) ...
               + d_complex * abs(exact_full(tt)).^2 .* exact_full(tt) - gam * exact_full(tt);
Af = @(tt) A_full(f_full(tt), alpha, beta);          % A_h f，返回内点值

%% ==================== 数值解初始化 ====================
u_num = zeros(N+1, N+1, K+1);                        % 边界保持为零
u_num(:,:,1) = exact_full(0);

%% ==================== 第一步：线性化向后 Euler ====================
fprintf('Step 1 / %d (backward Euler, GMRES)\n', K);
U0 = u_num(2:end-1, 2:end-1, 1);
RHS1 = A_op(U0) + dt * (A_op(N_op(U0)) + Af(t(2)));
% (A_h - dt*c Λ_h) u^1 = RHS1，用 ADI 因子作预条件
Lx1 = Ax - dt*c_complex*Bx;   Ly1 = Ay - dt*c_complex*By;
[Lx1L, Lx1U, Lx1P] = lu(Lx1);   [Ly1L, Ly1U, Ly1P] = lu(Ly1);
opfun  = @(v) reshape(A_op(reshape(v, M, M)) - dt*c_complex*Lambda_op(reshape(v, M, M)), [], 1);
prefun = @(v) reshape(adi_solve(reshape(v, M, M), Lx1L, Lx1U, Lx1P, Ly1L, Ly1U, Ly1P), [], 1);
[u1, flag] = gmres(opfun, RHS1(:), 50, 1e-12, 200, prefun);
if flag ~= 0, warning('GMRES 未收敛 (flag = %d)', flag); end
u_num(2:end-1, 2:end-1, 2) = reshape(u1, M, M);

%% ==================== ADI 预计算 ====================
c1 = 2*dt*(1-theta)/(3-2*theta) * c_complex;
[LxL, LxU, LxP] = lu(Ax - c1 * Bx);
[LyL, LyU, LyP] = lu(Ay - c1 * By);

%% ==================== 时间步进 (k=2 到 K) ====================
for k = 2:K
    u_cur  = u_num(2:end-1, 2:end-1, k);
    u_prev = u_num(2:end-1, 2:end-1, k-1);
    u_tilde = 2*u_cur - u_prev;                                       % 外推
    u_hat = (4*(1-theta)*u_cur - (1-2*theta)*u_prev) / (3-2*theta);

    RHS_total = c_complex * theta * Lambda_op(u_cur) ...
              + c_complex * (1-theta) * Lambda_op(u_hat) ...
              + (1-theta) * (A_op(N_op(u_tilde)) + Af(t(k+1))) ...
              + theta * (A_op(N_op(u_cur)) + Af(t(k)));

    % (Ax - c1 Bx) Psi (Ay - c1 By) = RHS_total
    Psi = adi_solve(RHS_total, LxL, LxU, LxP, LyL, LyU, LyP);
    u_num(2:end-1, 2:end-1, k+1) = (dt / w0) * Psi + u_hat;   % D_tau u = Psi
end

%% ==================== 误差计算 ====================
err = zeros(K+1, 1);
for k = 1:K+1
    diff = u_num(:,:,k) - exact_full(t(k));
    err(k) = h * norm(diff(:));
end
fprintf('最大 L2 误差: %e\n', max(err));

figure;
semilogy(t, err, 'b-o', 'LineWidth', 1.5);
xlabel('t'); ylabel('L^2 error');
title(sprintf('误差随时间演化 (BDF2-\\theta ADI, \\theta=%g)', theta));
grid on;
toc;

%% ==================== 辅助函数 ====================
function g = gk_weights(mu, M)
% 分数阶中心差分系数 g_0, ..., g_{M-1}（稳定递推，避免 gamma 溢出）
    g = zeros(M, 1);
    g(1) = gamma(mu + 1) / gamma(mu/2 + 1)^2;
    for j = 1:M-1
        g(j+1) = (1 - (mu + 1) / (mu/2 + j)) * g(j);
    end
end

function V = A_full(F, alpha, beta)
% 紧致算子 A_h = Ax ⊗ Ay 作用于全网格（含边界）上的 F，返回内点值
    X = (1 - alpha/12) * F(2:end-1, :) + alpha/24 * (F(1:end-2, :) + F(3:end, :));
    V = (1 - beta/12) * X(:, 2:end-1) + beta/24 * (X(:, 1:end-2) + X(:, 3:end));
end

function Psi = adi_solve(R, LxL, LxU, LxP, LyL, LyU, LyP)
% 解 Lx Psi Ly^T = R（Lx, Ly 对称）：先 x 方向，再 y 方向
    Z = LxU \ (LxL \ (LxP * R));
    Psi = (LyU \ (LyL \ (LyP * Z.'))).';
end

function r = riesz_bump(x, mu, p)
% (1-x^2)_+^p 的 Riesz 导数 ∂^μ/∂|x|^μ = -(-Δ)^{μ/2}，|x| <= 1 (Dyda 2012)
    s = mu/2;
    const = 2^mu * gamma(s + 0.5) * gamma(p + 1) / (gamma(0.5) * gamma(p + 1 - s));
    r = -const * hyp2f1(s + 0.5, s - p, 0.5, x.^2);
end

function F = hyp2f1(a, b, c, z)
% 高斯超几何函数 2F1(a,b;c;z)，0 <= z <= 1；c-a-b 与 a+b-c 都不为整数。
% z <= 1/2 直接求和；z > 1/2 用 1-z 的连接公式 (Abramowitz-Stegun 15.3.6)。
    F = zeros(size(z));
    lo = z <= 0.5;
    F(lo) = f21_series(a, b, c, z(lo));
    w = 1 - z(~lo);
    if any(~lo(:))
        A = gamma(c) * gamma(c-a-b) / (gamma(c-a) * gamma(c-b));
        B = gamma(c) * gamma(a+b-c) / (gamma(a) * gamma(b));
        F(~lo) = A * f21_series(a, b, a+b-c+1, w) ...
               + B * w.^(c-a-b) .* f21_series(c-a, c-b, c-a-b+1, w);
    end
end

function S = f21_series(a, b, c, z)
    S = ones(size(z));  term = ones(size(z));
    for n = 0:500
        term = term .* (a+n) * (b+n) / ((c+n) * (n+1)) .* z;
        S = S + term;
        if all(abs(term(:)) <= 1e-17 * abs(S(:))), break; end
    end
end
