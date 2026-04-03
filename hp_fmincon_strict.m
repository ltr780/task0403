function [x, fval, x_hist] = hp_fmincon_strict(x0, objfun, A, b, Aeq, beq, ll, ul)
% wrapper function about fmincon with strict tolerance (GPLFM原始版本)
%
% 这个版本使用GPLFM原始的严格容差设置，确保充分优化超参数
%
% INPUT:
%  x0 (nx-by-1) = initial state
%  objfun (func) = objective function
%  A, b, Aeq, beq, ll, ul = fmincon inputs
%
% OUTPUT:
%  x (nx-by-1) = state at optimum
%  fval (float) = optimum value 
%  x_hist = gradient descent history

    x_hist = [];
    
    % 设置优化选项（原GPLFM版本）
    options = optimset('fmincon');
    options = optimset('OutputFcn', @outfun);
    options = optimset(options, 'LargeScale', 'off');
    options = optimset(options, 'Display', 'Iter');
    
    % 关键：严格的容差设置
    % MaxIter: 最大迭代次数 (默认400，GPLFM用200)
    % TolX: 变量变化容差 (默认1e-7，GPLFM用1e-12 - 严格10万倍！)
    % TolCon: 约束容差 (默认1e-6，GPLFM用1e-12)
    % TolFun: 函数值容差 (默认1e-7，GPLFM用1e-12)
    options = optimset(options, 'MaxIter', 200);
    options = optimset(options, 'TolX', 1e-12);      % ← 严格的变量容差
    options = optimset(options, 'TolCon', 1e-12);    % ← 严格的约束容差
    options = optimset(options, 'TolFun', 1e-12);    % ← 严格的函数值容差
    
    % 可选：添加更详细的显示
    options = optimset(options, 'OutputFcn', @outfun_detailed);
    
    % 运行fmincon
    [x, fval] = fmincon(objfun, x0, A, b, Aeq, beq, ll, ul, [], options);
    
    % 内部函数：记录迭代历史
    function stop = outfun(x, optimvalues, state)
        stop = false;
        if isequal(state, 'iter')
            x_hist = [x_hist, x];
        end
    end

    % 内部函数：详细的迭代输出
    function stop = outfun_detailed(x, optimvalues, state)
        stop = false;
        if isequal(state, 'iter')
            x_hist = [x_hist, x];
            % 可选：显示详细信息
            % fprintf('  Iter: %d, fval: %.6e, |step|: %.2e\n', ...
            %     optimvalues.iteration, optimvalues.fval, optimvalues.stepsize);
        end
    end

end