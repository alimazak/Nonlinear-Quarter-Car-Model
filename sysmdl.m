%% sysmdl.m — EKF + PID + LQR (
clear; close all; clc;

%% --- Parameters ---
m1=320; m2=40;
c1=1200; c2=4000;
alfa1=180; alfa2=20;
k1=18000; k2=200000;

step   = 1/1000;
t_end  = 10;
Kp=12000; Ki=500; Kd=900;

% Road Bump Parameters
a = 0.3;    % bump height
v = 20;     % vehicle speed
lambda = 10; % bump length

%% --- LQR Design ---
A_lin = [ 0       1        0              0;
    -k1/m1  -c1/m1   k1/m1       c1/m1;
    0       0        0              1;
    k1/m2  c1/m2  -(k1+k2)/m2  -(c1+c2)/m2 ];
B_lin = [0; -1/m1; 0; 1/m2];

q1 = diag([100000 1000 100000 1000]);
r1 = 0.001;
kk_lqr = lqr(A_lin, B_lin, q1, r1);   % u = -kk_lqr * x_hat

%% --- EKF settings ---
% Process measurement covariances
Q = 1e-6 * eye(4);
R = 1e-4 * diag([10 10 100 1]);
H = eye(4);
I4 = eye(4);
Bd = B_lin * step;     %Seperate input matrix for prediction

% Two seperate filter covariances for PID and LQR

P_pid = 1e-4 * eye(4);
P_lqr = 1e-4 * eye(4);

%% --- Initial Conditions ---
x0         = zeros(1,6);
x0_contr   = zeros(1,6);
x0_contr_n = zeros(1,6);
x0_contr_un= zeros(1,6);
x0_lqr_un  = zeros(1,6);
x0_lqr_n   = zeros(1,6);
x0_lqr     = zeros(1,6);

% EKF Intialization (small random deviations)
xhat  = 1e-4*randn(4,1);   % for PID
xhalt = 1e-4*randn(4,1);   % for LQR

% PID errors
previous_error    = 0;
previous_error_n  = 0;
previous_error_un = 0;

% Control Inputs
u   = 0;       % PID (EKF based)
u_n = 0;       % PID (with noise)
u_e = 0;       % PID (without noise)
u_l = 0;       % LQR (EKF based)
u_ln= 0;       % LQR (without noise)
u_nl= 0;       % LQR (with noise)

%% --- Appending Data ---
x_all      = [];   k_all      = [];
x_all_c    = [];   k_all_c    = [];
x_all_n    = [];   k_all_n    = [];

x_all_cun  = [];   k_all_cun  = [];
x_all_lqrun= [];   k_all_lqrun= [];

x_all_cn   = [];   k_all_cn   = [];
x_all_lqr  = [];   k_all_lqr  = [];
x_all_lqrn = [];   k_all_lqrn = [];
x_all_lqrnn= [];   k_all_lqrnn= [];

% For each step
N = round(t_end/step) + 1;
w_all   = zeros(N,6);
j_all   = zeros(N,4);
x_all_h = zeros(N,4); k_all_h = zeros(N,1);   % PID-EKF estimation and time
x_all_hl= zeros(N,4); k_all_hl= zeros(N,1);   % LQR-EKF estimation and time

%% --- Main Loop ---
for t = 0:step:t_end
    idx = round(t/step) + 1;

    if t >= 1 && t <= 1 + lambda/v
        dx     = (a/2) * (1 - cos(2*pi*(v/lambda)*t));
        dx_dot = (a*pi*v/lambda) * sin(2*pi*(v/lambda)*t);
    else
        dx = 0; dx_dot = 0;
    end

    u_pid_applied = u;
    u_lqr_applied = u_l;

    %% --- Open Loop ---
    [k_nc, x_nc] = ode45(@(t_,x_) odefcn(t_, x_, 0,   dx, dx_dot), [t, t+step], x0,          odeset('MaxStep',step));
    x_all = [x_all; x_nc]; k_all = [k_all; k_nc];

    %% --- PID (Without Noise) ---
    [k_contr_un, x_contr_un] = ode45(@(t_,x_) odefcn(t_, x_, u_e, dx, dx_dot), [t, t+step], x0_contr_un, odeset('MaxStep',step));
    x_all_cun = [x_all_cun; x_contr_un]; k_all_cun = [k_all_cun; k_contr_un];

    et_un  = x_contr_un(end,3) - x_contr_un(end,1);
    D_un   = Kd * (et_un - previous_error_un) / step;
    u_e    = Kp*et_un + Ki*x_contr_un(end,5) + D_un;

    %% --- LQR (Without Noise) ---
    [k_lqr_un, x_lqr_un] = ode45(@(t_,x_) odefcn(t_, x_, u_ln, dx, dx_dot), [t, t+step], x0_lqr_un, odeset('MaxStep',step));
    x_all_lqrun = [x_all_lqrun; x_lqr_un]; k_all_lqrun = [k_all_lqrun; k_lqr_un];

    u_ln = -kk_lqr * x_lqr_un(end,1:4)';    % open-loop tahmine göre LQR

    %% --- Process Noise (only for the first 4 states) ---
    w = [1e-4*randn, 1e-3*randn, 1e-4*randn, 1e-4*randn, 0, 0];
    w_all(idx,:) = w;

    %% --- PID (Process Noise) ---
    x0_contr = x0_contr + w;
    [k_contr, x_contr] = ode45(@(t_,x_) odefcn(t_, x_, u,   dx, dx_dot), [t, t+step], x0_contr, odeset('MaxStep',step));
    x_all_c = [x_all_c; x_contr]; k_all_c = [k_all_c; k_contr];

    % Measurement Noise
    m_noi = size(x_contr,1);
    j = [0.01*randn(m_noi,1), 0.01*randn(m_noi,1), 0.01*randn(m_noi,1), 0.001*randn(m_noi,1)];
    j_all(idx,:) = j(end,:);
    x_noi = x_contr(:,1:4) + j(:,1:4);
    x_all_n = [x_all_n; x_noi]; k_all_n = [k_all_n; k_contr];

    %% --- EKF (PID) : Prediction + Update ---
    % Linearization (continuous-time Jacobian) and basic Discretization
    F  = jacobian(xhat);
    Fd = eye(4) + F*step;
    Qd = Q*step;

    % Prediction
    xhat  = Fd * xhat + Bd * u_pid_applied;
    P_pid = Fd * P_pid * Fd.' + Qd;

    % Update
    z_meas = x_noi(end,1:4)';
    S  = H * P_pid * H.' + R;
    Kf = P_pid * H' / S;
    xhat  = xhat + Kf * (z_meas - H*xhat);
    P_pid = (I4 - Kf*H) * P_pid * (I4 - Kf*H).' + Kf*R*Kf.';  % Joseph form

    x_all_h(idx,1:4) = xhat.';
    k_all_h(idx,1)   = k_contr(end);

    %% --- PID Control (EKF) ---
    et  = xhat(3) - xhat(1);
    D   = Kd * (et - previous_error) / step;
    u   = Kp*et + Ki*x_contr(end,5) + D;

    %% --- PID (noisy) ---
    x0_contr_n = x0_contr_n + w;
    [k_contr_n, x_contr_n] = ode45(@(t_,x_) odefcn(t_, x_, u_n, dx, dx_dot), [t, t+step], x0_contr_n, odeset('MaxStep',step));
    x_all_cn = [x_all_cn; x_contr_n]; k_all_cn = [k_all_cn; k_contr_n];

    x_noi_c = x_contr_n(end,1:4) + j(end,1:4);
    et_n    = x_noi_c(3) - x_noi_c(1);
    D_n     = Kd * (et_n - previous_error_n) / step;
    u_n     = Kp*et_n + Ki*x_contr_n(end,5) + D_n;

    %% --- LQR (noisy) ---
    x0_lqr_n = x0_lqr_n + w;
    [k_lqr_n, x_lqr_n] = ode45(@(t_,x_) odefcn(t_, x_, u_nl, dx, dx_dot), [t, t+step], x0_lqr_n, odeset('MaxStep',step));
    x_all_lqrnn = [x_all_lqrnn; x_lqr_n]; k_all_lqrnn = [k_all_lqrnn; k_lqr_n];

    x_noi_l = x_lqr_n(end,1:4) + j(end,1:4);
    u_nl    = -kk_lqr * x_noi_l.';

    %% --- LQR (EKF) ---
    x0_lqr = x0_lqr + w;
    [k_lqr, x_lqr] = ode45(@(t_,x_) odefcn(t_, x_, u_l, dx, dx_dot), [t, t+step], x0_lqr, odeset('MaxStep',step));
    x_all_lqr = [x_all_lqr; x_lqr]; k_all_lqr = [k_all_lqr; k_lqr];

    % Measurement Noise for LQR
    n_noi = size(x_lqr,1);
    j2 = [0.01*randn(n_noi,1), 0.01*randn(n_noi,1), 0.01*randn(n_noi,1), 0.001*randn(n_noi,1)];
    x_noil = x_lqr(:,1:4) + j2(:,1:4);
    x_all_lqrn = [x_all_lqrn; x_noil]; k_all_lqrn = [k_all_lqrn; k_lqr];

    %% --- EKF (LQR) Prediction + Update ---
    Fl  = jacobian(xhalt);
    Fdl = eye(4) + Fl*step;

    xhalt = Fdl * xhalt + Bd * u_lqr_applied;
    P_lqr = Fdl * P_lqr * Fdl.' + Qd;

    z2   = x_noil(end,1:4)';
    Sl   = H * P_lqr * H.' + R;
    Kl   = P_lqr * H' / Sl;
    xhalt = xhalt + Kl * (z2 - H*xhalt);
    P_lqr = (I4 - Kl*H)*P_lqr*(I4 - Kl*H).' + Kl*R*Kl.';

    x_all_hl(idx,1:4) = xhalt.';
    k_all_hl(idx,1)   = k_lqr(end);

    % LQR Control (EKF)
    u_l = -kk_lqr * xhalt;

    %% --- Updating Variables ---
    previous_error    = et;
    previous_error_n  = et_n;
    previous_error_un = et_un;

    x0           = x_nc(end,:);
    x0_contr     = x_contr(end,:);
    x0_contr_n   = x_contr_n(end,:);
    x0_contr_un  = x_contr_un(end,:);
    x0_lqr_un    = x_lqr_un(end,:);
    x0_lqr_n     = x_lqr_n(end,:);
    x0_lqr       = x_lqr(end,:);
end

%% ------------------------- Plots -------------------------

try
    figure('NumberTitle', 'off','Name',"LQR vs Open Loop vs PID With Noise")
    subplot(2,2,1)
    plot(k_all_lqr,x_all_lqr(:,1),'LineWidth',0.8); hold on;
    plot(k_all_c,x_all_c(:,1),'LineWidth',0.8);
    plot(k_all,x_all(:,1),'LineWidth',0.8);
    title('$$X_1$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    subplot(2,2,2)
    plot(k_all_lqr,x_all_lqr(:,2),'LineWidth',0.8); hold on;
    plot(k_all_c,x_all_c(:,2),'LineWidth',0.8);
    plot(k_all,x_all(:,2),'LineWidth',0.8);
    title('$$\dot{X}_1$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    subplot(2,2,3)
    plot(k_all_lqr,x_all_lqr(:,3),'LineWidth',0.8); hold on;
    plot(k_all_c,x_all_c(:,3),'LineWidth',0.8);
    plot(k_all,x_all(:,3),'LineWidth',0.8);
    title('$$X_2$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    subplot(2,2,4)
    plot(k_all_lqr,x_all_lqr(:,4),'LineWidth',0.8); hold on;
    plot(k_all_c,x_all_c(:,4),'LineWidth',0.8);
    plot(k_all,x_all(:,4),'LineWidth',0.8);
    title('$$\dot{X}_2$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    sgtitle("LQR vs Open Loop vs PID With Noise")

    figure('NumberTitle', 'off','Name',"LQR vs Open Loop vs PID Without Noise")
    subplot(2,2,1)
    plot(k_all_lqrun,x_all_lqrun(:,1),'LineWidth',0.8); hold on;
    plot(k_all_cun,x_all_cun(:,1),'LineWidth',0.8);
    plot(k_all,x_all(:,1),'LineWidth',0.8);
    title('$$X_1$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    subplot(2,2,2)
    plot(k_all_lqrun,x_all_lqrun(:,2),'LineWidth',0.8); hold on;
    plot(k_all_cun,x_all_cun(:,2),'LineWidth',0.8);
    plot(k_all,x_all(:,2),'LineWidth',0.8);
    title('$$\dot{X}_1$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    subplot(2,2,3)
    plot(k_all_lqrun,x_all_lqrun(:,3),'LineWidth',0.8); hold on;
    plot(k_all_cun,x_all_cun(:,3),'LineWidth',0.8);
    plot(k_all,x_all(:,3),'LineWidth',0.8);
    title('$$X_2$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    subplot(2,2,4)
    plot(k_all_lqrun,x_all_lqrun(:,4),'LineWidth',0.8); hold on;
    plot(k_all_cun,x_all_cun(:,4),'LineWidth',0.8);
    plot(k_all,x_all(:,4),'LineWidth',0.8);
    title('$$\dot{X}_2$$ State','Interpreter','latex')
    legend('LQR','PID','Original','Interpreter','latex')
    sgtitle("LQR vs Open Loop vs PID Without Noise")

    figure('NumberTitle', 'off','Name',"PID With/out Noisy Input")
    subplot(2,2,1)
    plot(k_all_cn,x_all_cn(:,1),'LineWidth',1); hold on;
    plot(k_all_c,x_all_c(:,1),'LineWidth',1);
    plot(k_all_cun,x_all_cun(:,1),'LineWidth',0.8);
    plot(k_all,x_all(:,1),'LineWidth',0.8);
    title('$$X_1$$ State','Interpreter','latex')
    legend('PID With Noisy Signal','PID With EKF','PID Without Noise','Original','Interpreter','latex')
    subplot(2,2,2)
    plot(k_all_cn,x_all_cn(:,2),'LineWidth',1); hold on;
    plot(k_all_c,x_all_c(:,2),'LineWidth',1);
    plot(k_all_cun,x_all_cun(:,2),'LineWidth',0.8);
    plot(k_all,x_all(:,2),'LineWidth',0.8);
    title('$$\dot{X}_1$$ State','Interpreter','latex')
    legend('PID With Noisy Signal','PID With EKF','PID Without Noise','Original','Interpreter','latex')
    subplot(2,2,3)
    plot(k_all_cn,x_all_cn(:,3),'LineWidth',1); hold on;
    plot(k_all_c,x_all_c(:,3),'LineWidth',1);
    plot(k_all_cun,x_all_cun(:,3),'LineWidth',0.8);
    plot(k_all,x_all(:,3),'LineWidth',0.8);
    title('$$X_2$$ State','Interpreter','latex')
    legend('PID With Noisy Signal','PID With EKF','PID Without Noise','Original','Interpreter','latex')
    subplot(2,2,4)
    plot(k_all_cn,x_all_cn(:,4),'LineWidth',1); hold on;
    plot(k_all_c,x_all_c(:,4),'LineWidth',1);
    plot(k_all_cun,x_all_cun(:,4),'LineWidth',0.8);
    plot(k_all,x_all(:,4),'LineWidth',0.8);
    title('$$\dot{X}_2$$ State','Interpreter','latex')
    legend('PID With Noisy Signal','PID With EKF','PID Without Noise','Original','Interpreter','latex')
    sgtitle("PID With/out Noisy Input")

    figure('NumberTitle', 'off','Name',"LQR With/out Noisy Input")
    subplot(2,2,1)
    plot(k_all_lqrnn,x_all_lqrnn(:,1),'LineWidth',1); hold on;
    plot(k_all_lqr,x_all_lqr(:,1),'LineWidth',1);
    plot(k_all_lqrun,x_all_lqrun(:,1),'LineWidth',0.8);
    plot(k_all,x_all(:,1),'LineWidth',0.8);
    title('$$X_1$$ State','Interpreter','latex')
    legend('LQR With Noisy Signal','LQR With EKF','LQR Without Noise','Original','Interpreter','latex')
    subplot(2,2,2)
    plot(k_all_lqrnn,x_all_lqrnn(:,2),'LineWidth',1); hold on;
    plot(k_all_lqr,x_all_lqr(:,2),'LineWidth',1);
    plot(k_all_lqrun,x_all_lqrun(:,2),'LineWidth',0.8);
    plot(k_all,x_all(:,2),'LineWidth',0.8);
    title('$$\dot{X}_1$$ State','Interpreter','latex')
    legend('LQR With Noisy Signal','LQR With EKF','LQR Without Noise','Original','Interpreter','latex')
    subplot(2,2,3)
    plot(k_all_lqrnn,x_all_lqrnn(:,3),'LineWidth',1); hold on;
    plot(k_all_lqr,x_all_lqr(:,3),'LineWidth',1);
    plot(k_all_lqrun,x_all_lqrun(:,3),'LineWidth',0.8);
    plot(k_all,x_all(:,3),'LineWidth',0.8);
    title('$$X_2$$ State','Interpreter','latex')
    legend('LQR With Noisy Signal','LQR With EKF','LQR Without Noise','Original','Interpreter','latex')
    subplot(2,2,4)
    plot(k_all_lqrnn,x_all_lqrnn(:,4),'LineWidth',1); hold on;
    plot(k_all_lqr,x_all_lqr(:,4),'LineWidth',1);
    plot(k_all_lqrun,x_all_lqrun(:,4),'LineWidth',0.8);
    plot(k_all,x_all(:,4),'LineWidth',0.8);
    title('$$\dot{X}_2$$ State','Interpreter','latex')
    legend('LQR With Noisy Signal','LQR With EKF','LQR Without Noise','Original','Interpreter','latex')
    sgtitle("LQR With/out Noisy Input")
catch

end
