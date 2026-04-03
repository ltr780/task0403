function opt = hp_Optimizer_strict(niter, mdl, bds, data)
% 改进的超参数优化器 - 使用原GPLFM的严格容差
%
% INPUT:
%  niter (int) = 随机初始化次数（原来是1，现在推荐5-10）
%  mdl (struct) = 模态模型
%  bds (2×2) = 边界条件 [ls_min, ls_max; alpha_min, alpha_max]
%  data (ny×nsteps) = 测量加速度数据
%
% OUTPUT:
%  opt (struct) = 优化结果结构体

    opt = struct;
    opt.nhp = 2;                        % 2个超参数
    opt.x_0 = zeros(mdl.nx, 1);         % 先验均值
    opt.bounds = bds;                   % 边界
    opt.hp0 = zeros(opt.nhp, niter);    % 初始点
    opt.hp0_norm = zeros(opt.nhp, niter);
    opt.hp_opt = zeros(opt.nhp, niter);
    opt.fval = zeros(1, niter);
    opt.hp_hist = {};
    opt.fval_hist = {};
    
    % 目标函数（最小化）
    opt.objective = @(theta) hp_MinDist(theta, data, mdl, opt, @kernel_Matern52);
    
    fprintf('\n  运行%d次随机初始化...\n', niter);
    
    % 多次随机初始化
    for iter = 1:niter
        fprintf('  ━━ 初始化 %d/%d ━━\n', iter, niter);
        
        % 随机采样初始点（在[0,1]^2中）
        hp0_norm = rand(opt.nhp, 1);
        opt.hp0_norm(:, iter) = hp0_norm;
        
        % 缩放到实际范围
        opt.hp0(:, iter) = hp_rescale(hp0_norm, [], opt.bounds);
        
        fprintf('    初始点 (归一化): [%.4f, %.4f]\n', hp0_norm(1), hp0_norm(2));
        fprintf('    初始点 (实际): [%.6e, %.6e]\n', opt.hp0(1,iter), opt.hp0(2,iter));
        
        % 运行优化（使用严格容差）
        [hp_opt_norm, fval, opt.hp_hist{iter}] = hp_fmincon_strict(...
            hp0_norm, opt.objective, [], [], [], [], [0;0], [1;1]);
        
        opt.hp_opt(:, iter) = hp_rescale(hp_opt_norm, [], opt.bounds);
        opt.fval(iter) = fval;
        
        fprintf('    目标函数值: %.6e\n', fval);
        fprintf('    优化点 (实际): [%.6e, %.6e]\n', ...
            opt.hp_opt(2,iter), opt.hp_opt(1,iter));
        fprintf('    迭代次数: %d\n\n', size(opt.hp_hist{iter}, 2));
        
        % 记录历史中的函数值
        opt.fval_hist{iter} = [];
        for i = 1:size(opt.hp_hist{iter}, 2)
            opt.fval_hist{iter} = [opt.fval_hist{iter}, ...
                opt.objective(opt.hp_hist{iter}(:, i))];
        end
    end
    
    % 选择最佳优化结果
    [opt.fmin, opt.idx] = min(opt.fval);
    
    fprintf('\n  ═══════════════════════════════════\n');
    fprintf('  最优结果（来自初始化 %d）：\n', opt.idx);
    fprintf('  目标函数最小值: %.6e\n', opt.fmin);
    fprintf('  最优长度尺度: %.6e\n', opt.hp_opt(2, opt.idx));
    fprintf('  最优方差: %.6e\n', opt.hp_opt(1, opt.idx));
    fprintf('  ═══════════════════════════════════\n\n');

end