function run_formation_control()

    close all; clc;
    
    fprintf('1) running simulation...\n');
    results = run_simulation();
    
    fprintf('\n2) making animation file...\n');
    create_animation(results);
    
    fprintf('\n3) running analysis...\n');
    run_analysis(results);
    
    fprintf('\nfinished. figures ready and video = formation_animation.mp4\n');

end


function results = run_simulation()

    n  = 3;
    T  = 20;
    dt = 0.01;
    
    x0  = [0; 3; 5];
    y0  = [0; 1; 3];
    vx0 = zeros(n,1);
    vy0 = zeros(n,1);
    
    state0 = zeros(4*n, 1);
    for i = 1:n
        state0(4*i-3:4*i) = [x0(i); y0(i); vx0(i); vy0(i)];
    end
    
    L = 2;
    desired_formation = [
        0,            0;
        L,            0;
        L/2,          L*sqrt(3)/2
    ];
    
    A = ones(n,n) - eye(n);
    
    Kg = 2*eye(2);
    Dg = 3*eye(2);
    Kf = 1.5*eye(2);
    Df = 2*eye(2);
    
    omega = 0.3;
    radius = 3;
    
    time    = 0:dt:T;
    N_steps = length(time);
    states  = zeros(4*n, N_steps);
    states(:,1) = state0;
    
    formation_centers = zeros(2, N_steps);
    
    fprintf('simulation in progress...\n');
    
    for k = 1:N_steps-1
        t = time(k);
        current_state = states(:,k);
        
        xc_des  = radius * cos(omega * t);
        yc_des  = radius * sin(omega * t);
        vxc_des = -radius * omega * sin(omega * t);
        vyc_des =  radius * omega * cos(omega * t);
        
        formation_centers(:,k) = [xc_des; yc_des];
        
        u = zeros(2*n, 1);
        
        for i = 1:n
            idx = 4*i-3:4*i;
            hi  = current_state(idx(1:2));
            dhi = current_state(idx(3:4));
            
            hi_des  = [xc_des; yc_des] + desired_formation(i,:)';
            dhi_des = [vxc_des; vyc_des];
            
            h_tilde_i  = hi  - hi_des;
            dh_tilde_i = dhi - dhi_des;
            
            consensus_pos = zeros(2,1);
            consensus_vel = zeros(2,1);
            
            for j = 1:n
                if A(i,j) > 0
                    jdx = 4*j-3:4*j;
                    hj  = current_state(jdx(1:2));
                    dhj = current_state(jdx(3:4));
                    
                    hj_des  = [xc_des; yc_des] + desired_formation(j,:)';
                    dhj_des = [vxc_des; vyc_des];
                    
                    h_tilde_j  = hj  - hj_des;
                    dh_tilde_j = dhj - dhj_des;
                    
                    consensus_pos = consensus_pos + A(i,j) * (h_tilde_i  - h_tilde_j);
                    consensus_vel = consensus_vel + A(i,j) * (dh_tilde_i - dh_tilde_j);
                end
            end
            
            ui = -Kg * h_tilde_i - Dg * dh_tilde_i ...
                 - Kf * consensus_pos - Df * consensus_vel;
            
            u(2*i-1:2*i) = ui;
        end
        
        dstate = zeros(4*n, 1);
        for i = 1:n
            idx = 4*i-3:4*i;
            dstate(idx) = [current_state(idx(3));
                           current_state(idx(4));
                           u(2*i-1);
                           u(2*i)];
        end
        
        states(:,k+1) = states(:,k) + dt * dstate;
    end
    
    formation_centers(:,N_steps) = [radius * cos(omega * T); radius * sin(omega * T)];
    
    fprintf('simulation done.\n');
    
    x = zeros(n, N_steps);
    y = zeros(n, N_steps);
    for i = 1:n
        x(i,:) = states(4*i-3,:);
        y(i,:) = states(4*i-2,:);
    end
    
    colors = {'r', 'b', 'g'};

    figure('Name', 'Simulation: Trajectories', 'Position', [100 100 1000 800]);
    hold on; grid on;
    for i = 1:n
        plot(x(i,:), y(i,:), colors{i}, 'LineWidth', 2, 'DisplayName', sprintf('Robot %d', i));
        plot(x(i,1),  y(i,1),  [colors{i} 'o'], 'MarkerSize', 10, 'MarkerFaceColor', colors{i});
        plot(x(i,end),y(i,end),[colors{i} 's'], 'MarkerSize', 10, 'MarkerFaceColor', colors{i});
    end
    plot(formation_centers(1,:), formation_centers(2,:), 'k--', 'LineWidth', 1.5, 'DisplayName', 'Desired Center');
    xlabel('X Position (m)'); ylabel('Y Position (m)');
    title('Robot Trajectories and Formation Maneuvering');
    legend('Location', 'best'); axis equal;

    figure('Name', 'Simulation: Formation Shape', 'Position', [150 150 1200 400]);
    mid_idx = round(N_steps/2);
    
    subplot(1,3,1); hold on; grid on;
    plot(x(:,1), y(:,1), 'ro', 'MarkerSize', 12, 'MarkerFaceColor', 'r');
    plot([x(1,1) x(2,1); x(2,1) x(3,1); x(3,1) x(1,1)]', ...
         [y(1,1) y(2,1); y(2,1) y(3,1); y(3,1) y(1,1)]', 'k-');
    title('Initial Formation (t=0s)'); xlabel('X (m)'); ylabel('Y (m)'); axis equal;

    subplot(1,3,2); hold on; grid on;
    plot(x(:,mid_idx), y(:,mid_idx), 'bo', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
    plot([x(1,mid_idx) x(2,mid_idx); x(2,mid_idx) x(3,mid_idx); x(3,mid_idx) x(1,mid_idx)]', ...
         [y(1,mid_idx) y(2,mid_idx); y(2,mid_idx) y(3,mid_idx); y(3,mid_idx) y(1,mid_idx)]', 'k-');
    title(sprintf('Mid Formation (t=%.1fs)', time(mid_idx))); xlabel('X (m)'); ylabel('Y (m)'); axis equal;

    subplot(1,3,3); hold on; grid on;
    plot(x(:,end), y(:,end), 'go', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
    plot([x(1,end) x(2,end); x(2,end) x(3,end); x(3,end) x(1,end)]', ...
         [y(1,end) y(2,end); y(2,end) y(3,end); y(3,end) y(1,end)]', 'k-');
    title(sprintf('Final Formation (t=%.1fs)', T)); xlabel('X (m)'); ylabel('Y (m)'); axis equal;

    figure('Name', 'Simulation: Error Analysis', 'Position', [200 200 1200 800]);

    formation_errors = zeros(n, N_steps);
    for k = 1:N_steps
        t = time(k);
        xc_des_k = radius * cos(omega * t);
        yc_des_k = radius * sin(omega * t);
        for i = 1:n
            hi_des    = [xc_des_k; yc_des_k] + desired_formation(i,:)';
            hi_actual = [x(i,k); y(i,k)];
            formation_errors(i,k) = norm(hi_actual - hi_des);
        end
    end
    
    subplot(2,2,1); hold on; grid on;
    for i = 1:n
        plot(time, formation_errors(i,:), colors{i}, 'LineWidth', 2, 'DisplayName', sprintf('Robot %d', i));
    end
    xlabel('Time (s)'); ylabel('Position Error (m)');
    title('Formation Position Errors'); legend('Location', 'best');

    subplot(2,2,2); hold on; grid on;
    d12 = sqrt((x(1,:)-x(2,:)).^2 + (y(1,:)-y(2,:)).^2);
    d23 = sqrt((x(2,:)-x(3,:)).^2 + (y(2,:)-y(3,:)).^2);
    d31 = sqrt((x(3,:)-x(1,:)).^2 + (y(3,:)-y(1,:)).^2);
    plot(time, d12, 'r-', 'LineWidth', 2, 'DisplayName', 'Robot 1-2');
    plot(time, d23, 'b-', 'LineWidth', 2, 'DisplayName', 'Robot 2-3');
    plot(time, d31, 'g-', 'LineWidth', 2, 'DisplayName', 'Robot 3-1');
    plot([0 T], [L L], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Desired Distance');
    xlabel('Time (s)'); ylabel('Distance (m)');
    title('Inter-Robot Distances'); legend('Location', 'best');

    subplot(2,2,3); hold on; grid on;
    for i = 1:n
        v_mag = sqrt(states(4*i-1,:).^2 + states(4*i,:).^2);
        plot(time, v_mag, colors{i}, 'LineWidth', 2, 'DisplayName', sprintf('Robot %d', i));
    end
    xlabel('Time (s)'); ylabel('Speed (m/s)');
    title('Robot Velocities'); legend('Location', 'best');

    fprintf('\nSimulation Performance:\n');
    fprintf('Final position errors:\n');
    for i = 1:n
        fprintf('  Robot %d: %.4f m\n', i, formation_errors(i,end));
    end
    fprintf('\nFinal distances:\n');
    fprintf('  Robot 1-2: %.4f m (desired: %.2f m)\n', d12(end), L);
    fprintf('  Robot 2-3: %.4f m (desired: %.2f m)\n', d23(end), L);
    fprintf('  Robot 3-1: %.4f m (desired: %.2f m)\n', d31(end), L);
    
    results = struct();
    results.states            = states;
    results.time              = time;
    results.formation_centers = formation_centers;
    results.x                 = x;
    results.y                 = y;
    results.A                 = A;
    results.desired_formation = desired_formation;
    results.n                 = n;
    results.L                 = L;
    results.T                 = T;
    results.N_steps           = N_steps;
    results.colors            = colors;
    
end


function create_animation(results)

    states            = results.states;
    time              = results.time;
    formation_centers = results.formation_centers;
    x                 = results.x;
    y                 = results.y;
    n                 = results.n;
    colors            = results.colors;
    
    skip       = 10;
    robot_size = 15;
    
    fig = figure('Name', 'Animation', 'Position', [100 100 900 700]);
    
    try
        video = VideoWriter('formation_animation.mp4', 'MPEG-4');
        video.FrameRate = 30;
        open(video);
    catch E
        fprintf('could not open VideoWriter, skip video.\n');
        fprintf('error: %s\n', E.message);
        return;
    end
    
    fprintf('creating animation frames...\n');
    
    for k = 1:skip:length(time)
        clf;
        hold on; grid on;
        
        for i = 1:n
            plot(x(i,1:k), y(i,1:k), colors{i}, 'LineWidth', 1, ...
                 'HandleVisibility', 'off');
        end
        
        plot(formation_centers(1,1:k), formation_centers(2,1:k), 'k--', ...
             'LineWidth', 1.5, 'DisplayName', 'Desired Path');
        
        for i = 1:n
            plot(x(i,k), y(i,k), 'o', 'Color', colors{i}, ...
                 'MarkerSize', robot_size, 'MarkerFaceColor', colors{i}, ...
                 'DisplayName', sprintf('Robot %d', i));
            
            vx = states(4*i-1, k);
            vy = states(4*i,   k);
            v_mag = sqrt(vx^2 + vy^2);
            if v_mag > 0.01
                quiver(x(i,k), y(i,k), vx*0.3, vy*0.3, 0, colors{i}, ...
                       'LineWidth', 2, 'MaxHeadSize', 2, 'HandleVisibility', 'off');
            end
        end
        
        plot([x(1,k) x(2,k)], [y(1,k) y(2,k)], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
        plot([x(2,k) x(3,k)], [y(2,k) y(3,k)], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
        plot([x(3,k) x(1,k)], [y(3,k) y(1,k)], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
        
        plot(formation_centers(1,k), formation_centers(2,k), 'kx', ...
             'MarkerSize', 15, 'LineWidth', 3, 'DisplayName', 'Desired Center');
        
        center_x = mean(x(:,k));
        center_y = mean(y(:,k));
        plot(center_x, center_y, 'mo', 'MarkerSize', 10, ...
             'MarkerFaceColor', 'm', 'DisplayName', 'Actual Center');
        
        xlabel('X Position (m)'); ylabel('Y Position (m)');
        title(sprintf('Triangular Formation Control - Time: %.2f s', time(k)));
        legend('Location', 'northeast');
        
        axis_margin = 2;
        xlim([min(x(:)) - axis_margin, max(x(:)) + axis_margin]);
        ylim([min(y(:)) - axis_margin, max(y(:)) + axis_margin]);
        axis equal;
        
        drawnow;
        frame = getframe(fig);
        writeVideo(video, frame);
    end
    
    close(video);
    fprintf('animation saved: formation_animation.mp4\n');
    
end


function run_analysis(results)

    A                 = results.A;
    x                 = results.x;
    y                 = results.y;
    desired_formation = results.desired_formation;
    time              = results.time;

    L_mat = diag(sum(A,2)) - A;
    
    x0_example = [1; 5; 9];
    check_equil(L_mat, x0_example);
    check_speed(L_mat);
    measure_formation(x, y, desired_formation, time);
    

    function check_equil(Lm, x_start)
        fprintf('\nConsensus equilibrium example:\n');
        fprintf('x0 = [%s]\n', num2str(x_start'));
        
        [V, D] = eig(Lm');
        [~, idx] = min(abs(diag(D)));
        nu = V(:, idx);
        
        nu = real(nu / sum(nu));
        
        fprintf('weights nu:\n');
        for i_nu = 1:length(nu)
            fprintf('  nu(%d) = %.6f\n', i_nu, nu(i_nu));
        end
        
        x_eq = nu' * x_start;
        fprintf('equilibrium value: %.6f\n', x_eq);
        
        is_avg = all(abs(nu - 1/length(nu)) < 1e-6);
        if is_avg
            fprintf('average consensus (all equal weights)\n');
        else
            fprintf('weighted consensus (not equal weights)\n');
        end
    end

    function check_speed(Lm)
        fprintf('\nConvergence rate info:\n');
        
        eigenvalues = eig(Lm);
        real_parts  = sort(real(eigenvalues));
        
        nonzero_eigs = real_parts(abs(real_parts) > 1e-10);
        
        if ~isempty(nonzero_eigs)
            lambda_min = min(nonzero_eigs);
            fprintf('smallest non-zero eigenvalue: %.6f\n', lambda_min);
            fprintf('approx pattern: exp(-%.4f * t)\n', lambda_min);
            
            t_converge = -log(0.01) / lambda_min;
            fprintf('around time %.2f s for 99%%\n', t_converge);
        end
    end

    function measure_formation(x_in, y_in, df_in, time_in)
        n_in = size(x_in, 1);
        N_in = length(time_in);
        
        desired_distances = zeros(n_in, n_in);
        for i = 1:n_in
            for j = i+1:n_in
                desired_distances(i,j) = norm(df_in(i,:) - df_in(j,:));
            end
        end
        
        shape_errors = zeros(N_in, 1);
        for k = 1:N_in
            actual_distances = zeros(n_in, n_in);
            for i = 1:n_in
                for j = i+1:n_in
                    actual_distances(i,j) = sqrt((x_in(i,k)-x_in(j,k))^2 + (y_in(i,k)-y_in(j,k))^2);
                end
            end
            dist_errors = actual_distances - desired_distances;
            shape_errors(k) = sqrt(mean(dist_errors(dist_errors ~= 0).^2));
        end
        
        areas = 0.5 * abs(x_in(1,:).*(y_in(2,:)-y_in(3,:)) + ...
                          x_in(2,:).*(y_in(3,:)-y_in(1,:)) + ...
                          x_in(3,:).*(y_in(1,:)-y_in(2,:)));
        
        df = df_in;
        desired_area = 0.5 * abs(df(1,1)*(df(2,2)-df(3,2)) + ...
                                 df(2,1)*(df(3,2)-df(1,2)) + ...
                                 df(3,1)*(df(1,2)-df(2,2)));
        
        fprintf('\nFormation quality:\n');
        fprintf('mean shape error (last part): %.4f m\n', mean(shape_errors(end-100:end)));
        fprintf('max shape error: %.4f m\n', max(shape_errors));
        fprintf('desired area: %.4f m^2\n', desired_area);
        fprintf('mean area error: %.4f m^2\n', mean(abs(areas - desired_area)));
        
        figure('Name', 'Analysis: Formation Quality', 'Position', [400 200 1200 400]);
        
        subplot(1,2,1);
        plot(time_in, shape_errors, 'b-', 'LineWidth', 2);
        xlabel('Time (s)'); ylabel('Shape Error (m)');
        title('Formation Shape Preservation'); grid on;
        
        subplot(1,2,2);
        plot(time_in, areas, 'r-', 'LineWidth', 2, 'DisplayName', 'Actual');
        hold on;
        plot([time_in(1) time_in(end)], [desired_area desired_area], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Desired');
        xlabel('Time (s)'); ylabel('Area (m^2)');
        title('Formation Area Over Time'); legend('Location', 'best'); grid on;
    end

end