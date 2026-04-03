function hpopt = grid_search_hyperparameters(Mdl, acc_n, hp_bd)
% 使用网格搜索找到最优超参数（更稳定但较慢）
%
% INPUT:
%   Mdl: 状态空间模型
%   acc_n: 加速度数据
%   hp_bd: 超参数边界
%
% OUTPUT:
%   hpopt: 最优超参数

fprintf('网格搜索超参数...\n');

% 定义网格（对数空间）
n_alpha = 15;
n_ls = 15;

alpha_range = logspace(log10(hp_bd(2,1)), log10(hp_bd(2,2)), n_alpha);
ls_range = logspace(log10(hp_bd(1,1)), log10(hp_bd(1,2)), n_ls);

best_score = inf;
best_alpha = [];
best_ls = [];

% 网格搜索
fprintf('搜索 %d × %d = %d 个点...\n', n_alpha, n_ls, n_alpha*n_ls);

for i = 1:n_alpha
    for j = 1:n_ls
        alpha = alpha_range(i);
        ls = ls_range(j);
        
        % 评估
        try
            % 这里需要调用实际的GPLFM评估函数
            % 简化版本：使用似然函数
            score = evaluate_gp(alpha, ls, acc_n);
            
            if score < best_score
                best_score = score;
                best_alpha = alpha;
                best_ls = ls;
                
                if mod(i*j, 30) == 0
                    fprintf('  进度: %d/%d, 最优: alpha=%.6f, ls=%.6f, score=%.6f\n', ...
                        i*j, n_alpha*n_ls, best_alpha, best_ls, best_score);
                end
            end
        catch
            % 跳过评估失败的点
            continue;
        end
    end
end

hpopt = [best_alpha; best_ls];

fprintf('✓ 网格搜索完成\n');
fprintf('  最优方差: %.10f\n', best_alpha);
fprintf('  最优长度尺度: %.10f\n', best_ls);

end

function score = evaluate_gp(alpha, ls, y)
% 评估GP超参数的得分
% 分数越小越好

n = size(y, 2);

% 简单的核矩阵
t = (0:n-1)';
K = alpha^2 * exp(-(t - t').^2 / (2*ls^2));
K = K + 1e-6 * eye(n);

% 计算似然
try
    L = chol(K, 'lower');
    log_det = 2 * sum(log(diag(L)));
    
    % 计算二次型（避免直接求逆）
    alpha_term = 0;
    for i = 1:size(y, 1)
        z = L \ y(i, :)';
        alpha_term = alpha_term + sum(z.^2);
    end
    
    score = 0.5 * (log_det + alpha_term);
catch
    score = 1e10;
end

end