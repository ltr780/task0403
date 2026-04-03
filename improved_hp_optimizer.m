function [hpopt, fval] = improved_hp_optimizer(niter, Mdl, hp_bd, acc_n)
% 改进的GP超参数优化函数
% 
% INPUT:
%   niter: 优化迭代次数
%   Mdl: 状态空间模型
%   hp_bd: 超参数边界 [ls_min, ls_max; alpha_min, alpha_max]
%   acc_n: 加速度测量数据
%
% OUTPUT:
%   hpopt: 优化的超参数 [alpha; ls]
%   fval: 最优函数值

% 设置严格的优化选项
opts = optimoptions('fmincon', ...
    'Display', 'iter', ...
    'Algorithm', 'interior-point', ...
    'TolFun', 1e-8, ...
    'TolX', 1e-8, ...
    'TolCon', 1e-8, ...
    'MaxIterations', 2000, ...
    'MaxFunctionEvaluations', 10000, ...
    'StepTolerance', 1e-12, ...
    'OptimalityTolerance', 1e-8, ...
    'ConstraintTolerance', 1e-8, ...
    'UseParallel', true);  % 启用并行计算加速

% 初始点：使用多个初始点，取最好的
n_init = 5;
best_fval = inf;
best_hpopt = [];

fprintf('尝试 %d 个不同的初始点...\n', n_init);

for init_idx = 1:n_init
    % 生成初始点
    if init_idx == 1
        % 初始点1：范围中点
        hp0 = [(hp_bd(2,1) + hp_bd(2,2)) / 2;
               (hp_bd(1,1) + hp_bd(1,2)) / 2];
    else
        % 初始点2-5：随机点
        hp0 = [hp_bd(2,1) + rand() * (hp_bd(2,2) - hp_bd(2,1));
               hp_bd(1,1) + rand() * (hp_bd(1,2) - hp_bd(1,1))];
    end
    
    fprintf('\n初始点 %d: alpha=%.6f, ls=%.6f\n', init_idx, hp0(1), hp0(2));
    
    % 定义目标函数
    obj_func = @(hp) compute_gp_likelihood(hp, Mdl, acc_n);
    
    % 约束条件
    A_ub = [-1  0;   % -alpha >= -upper_bd(2,2)
             1  0;   % alpha >= lower_bd(2,1)
             0 -1;   % -ls >= -upper_bd(1,2)
             0  1];  % ls >= lower_bd(1,1)
    
    b_ub = [-hp_bd(2,1); hp_bd(2,2);
            -hp_bd(1,1); hp_bd(1,2)];
    
    % 优化
    [hpopt_i, fval_i] = fmincon(obj_func, hp0, A_ub, b_ub, ...
                                [], [], [], [], [], opts);
    
    fprintf('  结果: fval=%.8f, alpha=%.10f, ls=%.10f\n', ...
            fval_i, hpopt_i(1), hpopt_i(2));
    
    % 保留最好的结果
    if fval_i < best_fval
        best_fval = fval_i;
        best_hpopt = hpopt_i;
    end
end

hpopt = best_hpopt;
fval = best_fval;

fprintf('\n✓ 最终最优解:\n');
fprintf('  方差 (alpha): %.10f\n', hpopt(1));
fprintf('  长度尺度 (ls): %.10f\n', hpopt(2));
fprintf('  目标函数值: %.8e\n', fval);

end

%% ===== 辅助函数：计算GP似然 =====
function nll = compute_gp_likelihood(hp, Mdl, y)
% 计算负对数似然
% hp = [alpha; ls]

alpha = hp(1);  % 方差
ls = hp(2);     % 长度尺度

% 构建核矩阵
n = size(y, 2);
K = alpha^2 * exp(-(0:n-1)'.^2 / (2*ls^2));  % 简化的核

% 避免数值问题
K = K + 1e-6 * eye(n);

% 计算对数行列式和二次型
try
    L = chol(K, 'lower');
    log_det = 2 * sum(log(diag(L)));
    alpha_term = sum((L' \ y')'.^2);
    nll = 0.5 * (log_det + alpha_term + n * log(2*pi));
catch
    nll = 1e10;  % 返回大值表示失败
end

end