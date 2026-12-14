% Swing-up + H2 output-feedback stabilisation of a Furuta pendulum with a DC-motor model.
% Upright stabilisation: discrete LQR-type state feedback (Hamiltonian/CARE method) on the
% estimate of a hand-written Kalman filter (predict/correct). Swing-up: energy-based.
% Needs: MATLAB R2018b+ (yline). Control System Toolbox only for the optional dare check.
% Set the options below to save figures or record the animation.
clc; clear; close all;
rng(101);

opts = struct('record_video', true, ...    % writes furuta_h2_balancing.mp4 next to this script
              'save_figures', false);      % writes PNGs to ../results

p = struct( ...
    'la',    0.25,    ... % Arm length (m)
    'ma',    0.30,    ... % Arm mass (kg)
    'lp',    0.15,    ... % Pendulum length (m)
    'mp',    0.05,    ... % Pendulum mass (kg)
    'h',     0.30,    ... % Base height (m)
    'J',     1e-3,    ... % Base inertia (kg*m^2)
    'g',     9.81,    ... % Gravity (m/s^2)
    'c',     0.02,    ... % Arm viscous damping (N*m*s/rad)
    'b',     0.005,   ... % Pendulum viscous damping (N*m*s/rad)
    'R_m',   2.0,     ... % Armature resistance (Ohm)
    'L_m',   5e-3,    ... % Armature inductance (H)
    'K_t',   0.05,    ... % Torque constant (N*m/A)
    'K_e',   0.05,    ... % Back-EMF constant (V*s/rad)
    'N',     20,      ... % Gear ratio
    'V_max', 24.0     ... % Voltage limit (V)
);

n_x = 5;
n_u = 1;
Ts  = 0.005;
phi_switch = deg2rad(30);   % swing-up -> stabilisation handoff

% State: [theta; theta_dot; phi-pi; phi_dot; i]. Measured: theta, phi-pi, i
[A, B2, B1] = build_linear_matrices(p);
C = [1 0 0 0 0;
     0 0 1 0 0;
     0 0 0 0 1];

O = C;
for k = 1:n_x-1
    O = [O; C * A^k];
end
assert(rank(O) == n_x, 'Sensor set is not observable.');

% Zero-order-hold discretisation
M  = expm([A, B2; zeros(n_u, n_x + n_u)] * Ts);
Ad = M(1:n_x, 1:n_x);
Bd = M(1:n_x, n_x+1:end);
fprintf('Open-loop |eig(Ad)| = [%s]\n', num2str(abs(eig(Ad)).', '%.4f '));

% W is a spectral density, W = sigma^2*Ts, so sqrt(W/Ts)*randn has std sigma
sigma_w = [0.01; 0.005; 0.1];   % held std: arm torque (N*m), pendulum torque (N*m), voltage (V)
W  = diag(sigma_w.^2) * Ts;
Qd = Ts * (B1 * W * B1');
Qd = 0.5 * (Qd + Qd');

sigma_v = [deg2rad(0.10); deg2rad(0.10); 0.01];   % encoder, encoder, current sensor
Rd = diag(sigma_v.^2);

Q_h2 = diag([1, 1, 15, 1.5, 0.01]);
R_h2 = 0.5;
K_h2 = compute_h2_gain_hamiltonian(A, B2, Q_h2, R_h2);
fprintf('K_h2 = [%s]\n', num2str(K_h2, '%.3f '));

% Balancing run: start 0.1 rad from upright, swing-up disabled
N_steps = 1000;
x0_true = [0; 0; pi + 0.1; 0; 0];
w_seq   = sqrt(W/Ts) * randn(3, N_steps);
v_seq   = sqrt(Rd) * randn(3, N_steps);

sim_of = run_closed_loop_sim(p, Ad, Bd, C, Qd, Rd, K_h2, Ts, phi_switch, ...
                             x0_true, N_steps, w_seq, v_seq, true, false);
sim_fs = run_closed_loop_sim(p, Ad, Bd, C, Qd, Rd, K_h2, Ts, phi_switch, ...
                             x0_true, N_steps, w_seq, v_seq, false, false);

t = (0:N_steps-1) * Ts;
err_x = sim_of.X_err - sim_of.Xhat_err;

fig_track = figure('Color','w','Position',[60 60 1150 750]);
names = {'\theta (rad)', '\theta_{dot} (rad/s)', '\phi_{err} (rad)', '\phi_{dot} (rad/s)', 'i (A)'};
for idx = 1:5
    subplot(3,2,idx); hold on; grid on;
    plot(t, sim_of.X_err(idx,:),    'b-',  'LineWidth', 1.5);
    plot(t, sim_of.Xhat_err(idx,:), 'r--', 'LineWidth', 1.3);
    title(['State: ' names{idx}]); xlabel('Time (s)');
    if idx == 1, legend('True', 'Kalman estimate', 'Location', 'best'); end
end
subplot(3,2,6); hold on; grid on;
bound3 = 3 * sqrt(sim_of.P_diag_hist(3,:));
plot(t, err_x(3,:), 'k-',  'LineWidth', 1.2);
plot(t,  bound3,    'r--', 'LineWidth', 1.3);
plot(t, -bound3,    'r--', 'LineWidth', 1.3);
title('\phi_{err} estimation error with \pm3\sigma_P bounds');
xlabel('Time (s)'); ylabel('Error (rad)');
legend('\phi - \phi_{est}', '+3\sigma_P', '-3\sigma_P', 'Location', 'best');

fig_p33 = figure('Color','w','Position',[120 120 850 400]);
plot(t(1:60), sim_of.P_diag_hist(3,1:60), '-o', 'LineWidth', 1.4, 'MarkerSize', 4);
grid on; xlabel('Time (s)'); ylabel('P_{3,3} (rad^2)');
title('Posterior variance P_{3,3}');

% Innovation should be zero-mean and white
innov = sim_of.innov_hist;
m1  = mean(innov(1,:));
r0  = mean((innov(1,:) - m1).^2);
r1  = mean((innov(1,1:end-1) - m1) .* (innov(1,2:end) - m1));
fprintf('Innovation mean = [%s]\n', num2str(mean(innov,2).', '%.3e '));
fprintf('Innovation lag-1 autocorr (theta channel) = %.4f\n', r1/r0);

% Steady state vs dare: dare returns the prior covariance and the predictor gain
if exist('dare', 'file')
    [P_dare, ~, G] = dare(Ad', C', Qd, Rd);
    L_dare  = G';
    P_prior = Ad * sim_of.P_hist(:,:,end) * Ad' + Qd;
    L_ss    = P_prior * C' / (C * P_prior * C' + Rd);
    fprintf('||P_prior - P_dare||_F = %.3e\n', norm(P_prior - P_dare, 'fro'));
    fprintf('||Ad*L_ss - L_dare||_F = %.3e\n', norm(Ad * L_ss - L_dare, 'fro'));
end

fprintf('Cost -> output feedback: %.4f | full state: %.4f\n', sim_of.cost, sim_fs.cost);

fig_cmp = figure('Color','w','Position',[160 100 950 420]);
subplot(1,2,1); hold on; grid on;
plot(t, sim_fs.X_err(3,:),    'k--', 'LineWidth', 1.4);
plot(t, sim_of.X_err(3,:),    'b-',  'LineWidth', 1.4);
plot(t, sim_of.Xhat_err(3,:), 'r:',  'LineWidth', 1.4);
xlabel('Time (s)'); ylabel('\phi_{err} (rad)'); title('Pendulum error \phi_{err}');
legend('Full-state true', 'Output-FB true', 'Output-FB estimate', 'Location', 'best');
subplot(1,2,2); hold on; grid on;
plot(t, sim_fs.U_log, 'k--', 'LineWidth', 1.3);
plot(t, sim_of.U_log, 'b-',  'LineWidth', 1.1);
xlabel('Time (s)'); ylabel('V_{in} (V)'); title('Control input: -Kx vs -Kx_{est}');
legend('Full-state', 'Output-FB', 'Location', 'best');

% Swing-up from hanging, filter starts at handoff
N_sw = 1400;
w_sw = sqrt(W/Ts) * randn(3, N_sw);
v_sw = sqrt(Rd) * randn(3, N_sw);
sim_sw = run_closed_loop_sim(p, Ad, Bd, C, Qd, Rd, K_h2, Ts, phi_switch, ...
                             [0; 0; 0.1; 0; 0], N_sw, w_sw, v_sw, true, true);

t_sw = (0:N_sw-1) * Ts;
phi_true = unwrap(sim_sw.X_full(3,:));
branch   = round((phi_true - pi) / (2*pi));
phi_est  = pi + 2*pi*branch + sim_sw.Xhat_err(3,:);
phi_est(~sim_sw.kf_on) = NaN;

fig_swing = figure('Color','w','Position',[180 120 950 420]);
subplot(1,2,1); hold on; grid on;
plot(t_sw, phi_true, 'b-',  'LineWidth', 1.5);
plot(t_sw, phi_est,  'r--', 'LineWidth', 1.3);
yline(pi + 2*pi*round((phi_true(end) - pi) / (2*pi)), 'g--');
xlabel('Time (s)'); ylabel('\phi (rad)'); title('Swing-up to upright');
legend('True \phi', 'Kalman estimate', 'Target \pi (mod 2\pi)', 'Location', 'best');
subplot(1,2,2); grid on;
plot(t_sw, sim_sw.X_full(1,:), 'b-', 'LineWidth', 1.4);
xlabel('Time (s)'); ylabel('\theta (rad)'); title('Arm angle \theta');

if opts.record_video
    % Saved next to this script (or the current folder if run from the Command Window)
    vid_path = fullfile(fileparts(mfilename('fullpath')), 'furuta_h2_balancing.mp4');
    record_balancing_video(t_sw, sim_sw.X_full, p, vid_path);
    fprintf('Video saved to %s\n', vid_path);
end

if opts.save_figures
    out_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    saveas(fig_track, fullfile(out_dir, 'h2_state_tracking.png'));
    saveas(fig_p33,   fullfile(out_dir, 'h2_P33.png'));
    saveas(fig_cmp,   fullfile(out_dir, 'h2_output_vs_full_state.png'));
    saveas(fig_swing, fullfile(out_dir, 'h2_swingup.png'));
end

function [A, B2, B1] = build_linear_matrices(p)
    alpha   = p.J + (1/3)*p.ma*p.la^2 + p.mp*p.la^2;
    beta    = (1/3)*p.mp*p.lp^2;
    gamma_c = (1/2)*p.mp*p.la*p.lp;
    delta   = (1/2)*p.mp*p.g*p.lp;
    detM0   = alpha*beta - gamma_c^2;
    NKt = p.N * p.K_t;
    KeN = p.K_e * p.N;

    A = [0,                  1,                     0,                 0,                 0;
         0,  -p.c*beta/detM0,    gamma_c*delta/detM0, -p.b*gamma_c/detM0, beta*NKt/detM0;
         0,                  0,                     0,                 1,                 0;
         0, -p.c*gamma_c/detM0,    alpha*delta/detM0,   -p.b*alpha/detM0, gamma_c*NKt/detM0;
         0,        -KeN/p.L_m,                     0,                 0,       -p.R_m/p.L_m];

    B2 = [0; 0; 0; 0; 1/p.L_m];

    B1 = [0,               0,                0;
          beta/detM0,     -gamma_c/detM0,   0;
          0,               0,                0;
         -gamma_c/detM0,   alpha/detM0,     0;
          0,               0,                1/p.L_m];
end

function K = compute_h2_gain_hamiltonian(A, B2, Q, R)
    n = size(A, 1);
    H = [A,  -B2 * (R \ B2');
        -Q,  -A'];
    [V, D] = eig(H);
    M = V(:, real(diag(D)) < 0);
    P = M(n+1:2*n, :) / M(1:n, :);
    P = real(0.5 * (P + P'));
    K = real((R \ B2') * P);
end

function sim = run_closed_loop_sim(p, Ad, Bd, C, Qd, Rd, K, Ts, phi_switch, ...
                                   x0, N_steps, w_seq, v_seq, use_kf, enable_swingup)
    n_x = 5;
    I5  = eye(n_x);

    X_full   = zeros(n_x, N_steps);
    X_err    = zeros(n_x, N_steps);
    Xhat_err = zeros(n_x, N_steps);
    U_log    = zeros(1, N_steps);
    P_diag   = zeros(n_x, N_steps);
    P_hist   = zeros(n_x, n_x, N_steps);
    innov    = zeros(size(C, 1), N_steps);
    kf_on    = false(1, N_steps);

    x = x0(:);

    % Deliberately wrong initial estimate, large initial covariance
    xhat = [0.25; -0.40; -0.35; 0.50; -0.20];
    P    = diag([1.0, 2.0, 1.0, 2.0, 0.5]);

    kf_active = ~enable_swingup;
    u_prev    = 0;
    cost      = 0;
    Q_cost    = diag([1, 1, 15, 1.5, 0.01]);
    R_cost    = 0.5;

    beta_n  = (1/3)*p.mp*p.lp^2;
    delta_n = (1/2)*p.mp*p.g*p.lp;

    for k = 1:N_steps
        t_k = (k - 1) * Ts;

        x_err = [x(1); x(2); wrap_pi(x(3) - pi); x(4); x(5)];
        y     = C * x_err + v_seq(:, k);

        if enable_swingup && ~kf_active && abs(y(2)) < phi_switch
            kf_active = true;
            xhat = [y(1); 0; y(2); 0; y(3)];
            P    = diag([0.05, 1.0, 0.05, 1.0, 0.05]);
        end

        if use_kf && kf_active
            xhat_m = Ad * xhat + Bd * u_prev;
            P_m    = Ad * P * Ad' + Qd;
            P_m    = 0.5 * (P_m + P_m');

            nu   = y - C * xhat_m;
            S    = C * P_m * C' + Rd;
            L    = (P_m * C') / S;
            xhat = xhat_m + L * nu;
            P    = (I5 - L*C) * P_m * (I5 - L*C)' + L * Rd * L';   % Joseph form
            P    = 0.5 * (P + P');
        else
            nu = y - C * xhat;
        end

        P_diag(:, k)    = diag(P);
        P_hist(:, :, k) = P;
        innov(:, k)     = nu;
        X_full(:, k)    = x;
        X_err(:, k)     = x_err;
        Xhat_err(:, k)  = xhat;
        kf_on(k)        = kf_active;

        if kf_active
            if use_kf, u_cmd = -K * xhat; else, u_cmd = -K * x_err; end
        else
            E     = 0.5*beta_n*x(4)^2 + delta_n*(1 - cos(x(3)));
            tau_s = 30*(2*delta_n - E)*tanh(x(4)*cos(x(3))/0.1);
            tau_c = -1.5*x(1) - 0.05*x(2);
            i_des = (tau_s + tau_c) / (p.N * p.K_t);
            u_cmd = p.R_m * i_des + p.K_e * p.N * x(2);
        end

        u = max(min(u_cmd, p.V_max), -p.V_max);
        U_log(k) = u;
        u_prev   = u;
        cost     = cost + (x_err' * Q_cost * x_err + R_cost * u^2) * Ts;

        w_k = w_seq(:, k);
        [~, Xs] = ode45(@(t, s) furuta_ode_rhs(t, s, u, w_k, p), [t_k, t_k + Ts], x, ...
                        odeset('RelTol',1e-6,'AbsTol',1e-8));
        x = Xs(end, :).';
    end

    sim.X_full      = X_full;
    sim.X_err       = X_err;
    sim.Xhat_err    = Xhat_err;
    sim.U_log       = U_log;
    sim.P_diag_hist = P_diag;
    sim.P_hist      = P_hist;
    sim.innov_hist  = innov;
    sim.kf_on       = kf_on;
    sim.cost        = cost;
end

function dx = furuta_ode_rhs(~, x, V_in, w, p)
    theta_dot = x(2);
    phi       = x(3);
    phi_dot   = x(4);
    i_motor   = x(5);

    alpha   = p.J + (1/3)*p.ma*p.la^2 + p.mp*p.la^2;
    beta    = (1/3)*p.mp*p.lp^2;
    gamma_c = (1/2)*p.mp*p.la*p.lp;
    delta   = (1/2)*p.mp*p.g*p.lp;

    tau_motor = p.N * p.K_t * i_motor + w(1);
    tau_pend  = w(2);

    Den = alpha*beta + beta^2*sin(phi)^2 - (gamma_c*cos(phi))^2;

    U = -beta*sin(2*phi)*theta_dot*phi_dot ...
        + gamma_c*sin(phi)*phi_dot^2 ...
        - p.c*theta_dot + tau_motor;

    V_mech = 0.5*beta*sin(2*phi)*theta_dot^2 ...
             - delta*sin(phi) ...
             - p.b*phi_dot + tau_pend;

    theta_dd = (beta*U - gamma_c*cos(phi)*V_mech) / Den;
    phi_dd   = (-gamma_c*cos(phi)*U + (alpha + beta*sin(phi)^2)*V_mech) / Den;
    di_dt    = (V_in + w(3) - p.R_m*i_motor - p.K_e*p.N*theta_dot) / p.L_m;

    dx = [theta_dot; theta_dd; phi_dot; phi_dd; di_dt];
end

function record_balancing_video(t_grid, X_full, p, filename)
    % Fixed-size, non-resizable figure so every frame has identical dimensions
    fig = figure('Color','w', 'Units','pixels', 'Position',[100 100 960 720], ...
                 'WindowStyle','normal', 'Resize','off');
    ax = axes('Parent', fig, 'Position', [0.08 0.08 0.84 0.82]);
    hold(ax, 'on'); grid(ax, 'on');
    axis(ax, [-0.4 0.4 -0.4 0.4 0 0.6]);
    daspect(ax, [1 1 1]);
    view(ax, 45, 30);
    xlabel(ax, 'X (m)'); ylabel(ax, 'Y (m)'); zlabel(ax, 'Z (m)');
    title(ax, 'Furuta pendulum: H_2 + Kalman');

    plot3(ax, [0 0], [0 0], [0 p.h], 'k', 'LineWidth', 4);
    arm1 = plot3(ax, [0 0], [0 0], [0 0], 'b-', 'LineWidth', 3);
    arm2 = plot3(ax, [0 0], [0 0], [0 0], 'r-', 'LineWidth', 3);

    fps   = 30;
    t_vid = 0:(1/fps):max(t_grid);
    X_vid = interp1(t_grid, X_full.', t_vid).';

    vw = VideoWriter(filename, 'MPEG-4');
    vw.FrameRate = fps;
    open(vw);

    for k = 1:length(t_vid)
        if ~isgraphics(fig), break; end
        th = X_vid(1, k);
        ph = X_vid(3, k);

        xb = p.la*cos(th);
        yb = p.la*sin(th);
        xp = xb - p.lp*sin(ph)*sin(th);
        yp = yb + p.lp*sin(ph)*cos(th);
        zp = p.h - p.lp*cos(ph);

        set(arm1, 'XData', [0 xb], 'YData', [0 yb], 'ZData', [p.h p.h]);
        set(arm2, 'XData', [xb xp], 'YData', [yb yp], 'ZData', [p.h zp]);
        drawnow;

        % print(...,'-RGBImage') renders at a fixed size independent of screen DPI scaling
        frame = print(fig, '-RGBImage', '-r100');
        if k == 1
            sz = size(frame);
            % H.264 needs even dimensions
            sz = sz - mod(sz, 2);
        end
        writeVideo(vw, frame(1:sz(1), 1:sz(2), :));
    end
    close(vw);
    if isgraphics(fig), close(fig); end
end

function a = wrap_pi(a)
    a = mod(a + pi, 2*pi) - pi;
end