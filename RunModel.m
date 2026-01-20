function [t_all, y_all] = RunModel(a, b, c, d, e, K, tspan, y0)
    t_start = tspan(1); 
    t_final = tspan(2);
    limit_val = -10.000; 
    
    options = odeset('Events', @(t,y) y_limit_event(t, y, limit_val), 'RelTol', 1e-6, 'MaxStep', 1e-1);
    
    % Initialize storage
    t_all = [];
    y_all = [];
    
    % Initialize current state
    curr_t = t_start;
    curr_y0 = y0(:); % Ensure it's a column vector for the solver

    while curr_t < t_final
        [t, y, te, ye, ie] = ode45(@(t,y) model_lv_system(t,y, a, b, c,d,e, K, limit_val), ...
                                   [curr_t t_final], curr_y0, options);
        
        % Append results (avoiding duplicate first points)
        if isempty(t_all)
            t_all = t;
            y_all = y;
        else
            t_all = [t_all; t(2:end)]; % Skip the first point to avoid duplicates
            y_all = [y_all; y(2:end, :)];
        end
        
        % Check if we stopped because of the event
        if ~isempty(te)
            curr_t = te(end);    % Restart from the event time
            curr_y0 = ye(end, :); % Get the state at event
            curr_y0(2) = 0;      % FORCE species y to extinction (0)
        else
            curr_t = t_final;    % Reach the end of tspan
        end
    end

   
 


end

% --- Helper Functions (keep these at the bottom) ---

function [value, isterminal, direction] = y_limit_event(t, y, limit_val)
    value = y(2) - limit_val; 
    isterminal = 1;           
    direction = -1;          
end

function dydt = model_lv_system(t, y, a, b, c, d, e, K, limit_val)
    dydt = zeros(2,1);
    % If y is already at or below limit, it stays at 0
    if y(2) <= limit_val
        dydt(2) = 0;
    else
        dydt(2) = (c-d-e)*y(2) + b*y(1)*y(2);
    end

    if y(1) <= limit_val
        dydt(1) = 0;
    else
        dydt(1) = a*y(1)*(1 - y(1)*K) - b*y(1)*y(2)+e*y(2);
    end
    %dydt(1) = a*y(1)*(1 - y(1)/K) - b*y(1)*y(2)+e*y(2);
end