% Improved Hyperparameter Optimization Script

function [best_params, best_objective_value] = hp_Optimizer_enhanced(objective_function, param_bounds, num_iterations)
    % Initialize best parameters and value
    best_params = zeros(size(param_bounds, 1), 1);
    best_objective_value = inf;

    % Adaptive bounds initialization
    adaptive_bounds = param_bounds;

    % Store the optimization landscape for visualization
    landscape = zeros(num_iterations, size(param_bounds, 1));

    for iter = 1:num_iterations
        % Sample parameters within adaptive bounds
        params = rand(size(param_bounds, 1), 1) .* (adaptive_bounds(:, 2) - adaptive_bounds(:, 1)) + adaptive_bounds(:, 1);
        
        % Evaluate the objective function
        objective_value = feval(objective_function, params);

        % Update best parameters and value
        if objective_value < best_objective_value
            best_objective_value = objective_value;
            best_params = params;
        end

        % Store the current parameters and value in the landscape
        landscape(iter, :) = params';

        % Gradient computation (finite difference)
        gradient = compute_gradient(objective_function, params);

        % Update adaptive bounds based on gradient
        adaptive_bounds = update_bounds(adaptive_bounds, params, gradient);
    end

    % Visualize optimization landscape
    visualize_landscape(landscape);
end

function gradient = compute_gradient(objective_function, params)
    epsilon = 1e-5; % Small change for finite difference
    gradient = zeros(size(params));
    
    for i = 1:length(params)
        params_up = params;
        params_down = params;
        params_up(i) = params_up(i) + epsilon;
        params_down(i) = params_down(i) - epsilon;
        
        gradient(i) = (feval(objective_function, params_up) - feval(objective_function, params_down)) / (2 * epsilon);
    end
end

function new_bounds = update_bounds(bounds, params, gradient)
    % Update bounds based on the gradient direction
    new_bounds = bounds;
    for i = 1:length(params)
        if gradient(i) > 0
            new_bounds(i, 2) = params(i);
        else
            new_bounds(i, 1) = params(i);
        end
    end
end

function visualize_landscape(landscape)
    % Simple 2D plot (extend as needed for higher dimensions)
    figure;
    plot3(landscape(:, 1), landscape(:, 2), landscape(:, 3), 'o-');
    xlabel('Parameter 1');
    ylabel('Parameter 2');
    zlabel('Objective Value');
    title('Optimization Landscape');
    grid on;
    view(3);
end
