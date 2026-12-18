%% MATLAB Script: Atomic Frequency Comb (AFC) Quantum Memory Simulation
% Reproduces key analytical plots from:
% Afzelius, Simon, de Riedmatten, and Gisin, Phys. Rev. A 79, 052329 (2009)
% "Multimode quantum memory based on atomic frequency combs"

clear; close all; clc;

%% 1. Parameters
F_vals = [2, 3, 4, 5, 10];      % Comb finesse F = Delta / gamma
d_max = 30;                     % Maximum peak optical depth
d_vec = linspace(0.01, d_max, 500);

% Gaussian tooth intrinsic dephasing factor (Eq. 9 in paper, approximated)
% For Gaussian teeth of FWHM gamma: d_tilde = (d / F) * sqrt(pi / (4*ln(2)))
gauss_factor = sqrt(pi / (4 * log(2)));

% 2. Figure 1: Forward vs. Backward Recall Efficiency vs. Optical Depth
figure('Name', 'AFC Recall Efficiency', 'Position', [100, 100, 950, 420]);
theme('light')

% --- Forward Recall ---
subplot(1, 2, 1);
hold on; grid on; box on;
colors = lines(length(F_vals));

for i = 1:length(F_vals)
    F = F_vals(i);
    d_tilde = (d_vec / F) * gauss_factor;
    % Dephasing factor for Gaussian teeth: exp(-pi^2 / (2*ln(2)*F^2))
    eta_deph = exp(-pi^2 / (2 * log(2) * F^2));
    % Forward efficiency (Eq. 11)
    eta_fwd = (d_tilde.^2) .* exp(-d_tilde) .* eta_deph;
    
    plot(d_vec, eta_fwd * 100, 'LineWidth', 1.8, 'Color', colors(i,:), ...
        'DisplayName', sprintf('F = %d', F));
end
title('Forward Recall Efficiency (Gaussian Teeth)');
xlabel('Peak Optical Depth, d');
ylabel('Efficiency, \eta (%)');
ylim([0 100]);
legend('Location', 'northeast');

% --- Backward Recall (with phase matching) ---
subplot(1, 2, 2);
hold on; grid on; box on;

for i = 1:length(F_vals)
    F = F_vals(i);
    d_tilde = (d_vec / F) * gauss_factor;
    eta_deph = exp(-pi^2 / (2 * log(2) * F^2));
    % Backward efficiency (Eq. 14)
    eta_bwd = (1 - exp(-d_tilde)).^2 .* eta_deph;
    
    plot(d_vec, eta_bwd * 100, 'LineWidth', 1.8, 'Color', colors(i,:), ...
        'DisplayName', sprintf('F = %d', F));
end
title('Backward Recall Efficiency (Gaussian Teeth)');
xlabel('Peak Optical Depth, d');
ylabel('Efficiency, \eta (%)');
ylim([0 100]);
legend('Location', 'southeast');

%% 3. Figure 2: Optimal Efficiency vs. Finesse F
F_sweep = linspace(1.5, 15, 300);
eta_deph_sweep = exp(-pi^2 ./ (2 * log(2) * F_sweep.^2));

% For forward recall, max occurs at d_tilde = 2 -> (4 * e^-2) ~ 54.1%
eta_fwd_max = (4 * exp(-2)) .* eta_deph_sweep;

% For backward recall, as d -> inf, (1 - exp(-d_tilde))^2 -> 1
eta_bwd_max = eta_deph_sweep;

figure('Name', 'Max Efficiency vs Finesse', 'Position', [150, 150, 600, 420]);
theme('light')
hold on; grid on; box on;
plot(F_sweep, eta_fwd_max * 100, 'b-', 'LineWidth', 2, 'DisplayName', 'Forward (at \tilde{d} = 2)');
plot(F_sweep, eta_bwd_max * 100, 'r--', 'LineWidth', 2, 'DisplayName', 'Backward (d \rightarrow \infty)');
title('Maximum AFC Efficiency vs. Finesse (Gaussian Teeth)');
xlabel('Finesse, F = \Delta / \gamma');
ylabel('Max Efficiency, \eta_{max} (%)');
ylim([0 100]);
legend('Location', 'southeast');

%% 4. Figure 3: Time-Domain AFC Echo Simulation (Linear Propagation)
% Simulates an input Gaussian pulse propagating through an AFC in frequency domain
Delta = 2*pi * 10e6;        % Comb spacing: 10 MHz (rad/s)
F_sim = 5;                  % Comb finesse
gamma = Delta / F_sim;      % Tooth FWHM (rad/s)
d_peak = 8;                 % Peak optical depth
N_teeth = 15;               % Number of teeth

% Frequency and time grids
Nt = 2^12;
t_max = 4 * (2*pi / Delta); % Simulate up to 4 echo times
t = linspace(-t_max/4, 3*t_max/4, Nt);
dt = t(2) - t(1);
omega = (-Nt/2 : Nt/2 - 1) * (2*pi / (Nt*dt));

% Construct the AFC optical depth profile d(omega)
d_omega = zeros(size(omega));
sigma_tooth = gamma / (2 * sqrt(2 * log(2)));
tooth_centers = (-floor(N_teeth/2):floor(N_teeth/2)) * Delta;

for c = tooth_centers
    d_omega = d_omega + d_peak * exp(-0.5 * ((omega - c) / sigma_tooth).^2);
end

% Compute complex absorption/dispersion via Hilbert transform (Kramers-Kronig)
% alpha(omega)*L = (d(omega)/2) * (1 + i * dispersion)
chi_imag = d_omega / 2;
chi_real = -imag(hilbert(chi_imag)); % Causal dispersion
H_omega = exp(-(chi_imag + 1i * chi_real)); % Transfer function (forward)

% Input Gaussian pulse (duration shorter than 1/Delta, broader than Gamma_AFC? No, inside bandwidth)
tau_p = 0.08 * (2*pi / Delta); % Pulse FWHM
E_in_t = exp(-4 * log(2) * (t / tau_p).^2);

% Propagate via FFT
E_in_w = fftshift(fft(ifftshift(E_in_t)));
E_out_w = E_in_w .* H_omega;
E_out_t = fftshift(ifft(ifftshift(E_out_w)));

% Plot AFC Profile and Time-Domain Echo
figure('Name', 'AFC Profile and Echo', 'Position', [200, 200, 950, 400]);
theme('light')

subplot(1, 2, 1);
plot(omega / (2*pi*1e6), d_omega, 'k', 'LineWidth', 1.2);
hold on; grid on; box on;
% Overlay input pulse spectrum (normalized to d_peak)
plot(omega / (2*pi*1e6), (abs(E_in_w)/max(abs(E_in_w))) * d_peak, 'r--', 'LineWidth', 1.5);
xlim([-60 60]);
title('AFC Spectrum & Input Pulse');
xlabel('Detuning, \delta / 2\pi (MHz)');
ylabel('Optical Depth, d(\delta)');
legend('AFC d(\delta)', 'Input Spectrum (a.u.)', 'Location', 'northeast');

subplot(1, 2, 2);
t_echo = 2*pi / Delta;
plot(t / t_echo, abs(E_in_t).^2, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Input Pulse');
hold on; grid on; box on;
plot(t / t_echo, abs(E_out_t).^2, 'b', 'LineWidth', 1.8, 'DisplayName', 'Output (Transmitted + Echo)');
xlim([-0.5 2.5]);
title(sprintf('AFC Echo (F = %d, d = %d)', F_sim, d_peak));
xlabel('Time, t / (2\pi/\Delta)');
ylabel('Normalized Intensity |E(t)|^2');
legend('Location', 'northeast');


%% ___________ EXTENSION ______________

% Extension: Multimode Pulse Train, Noise, and Repeated Memory Stages
clear; close all; clc;

% --- Tunable Parameters ---
N_modes = 5;            % Number of temporal modes (pulses) to store
M_stages = 2;           % Number of repeated/cascaded AFC memory stages
add_noise = true;       % Toggle noise on/off
snr_db = 20;            % Signal-to-noise ratio (dB) for optical/detector noise
tooth_jitter = 0.05;    % Fractional frequency jitter on comb teeth (0 = ideal)

% --- AFC Parameters ---
Delta = 2*pi * 10e6;    % Comb spacing: 10 MHz
t_echo = 2*pi / Delta;  % Storage time (100 ns)
F_sim = 6;              % Comb finesse
gamma = Delta / F_sim;  % Tooth FWHM
d_peak = 10;            % Peak optical depth
N_teeth = 25;           % Wider bandwidth to support multiple short modes

% --- Time & Frequency Grids ---
Nt = 2^13;
t = linspace(-0.2*t_echo, (M_stages + 1.5)*t_echo, Nt);
dt = t(2) - t(1);
omega = (-Nt/2 : Nt/2 - 1) * (2*pi / (Nt*dt));

% --- 1. Build Imperfect (Noisy) AFC Profile ---
d_omega = zeros(size(omega));
sigma_tooth = gamma / (2 * sqrt(2 * log(2)));
tooth_centers = (-floor(N_teeth/2):floor(N_teeth/2)) * Delta;

for c = tooth_centers
    % Add optional frequency jitter and optical depth fluctuation
    c_noisy = c + (add_noise * tooth_jitter * Delta * randn());
    d_noisy = d_peak * (1 + add_noise * 0.1 * randn());
    d_omega = d_omega + max(0, d_noisy) * exp(-0.5 * ((omega - c_noisy) / sigma_tooth).^2);
end

% Kramers-Kronig causal transfer function H(omega)
chi_imag = d_omega / 2;
chi_real = -imag(hilbert(chi_imag));
H_omega = exp(-(chi_imag + 1i * chi_real));

% --- 2. Build Multimode Input Pulse Train ---
% Automatically scale pulse width so N_modes fit cleanly inside one echo time
slot_width = 0.85 * t_echo / N_modes;
tau_p = 0.35 * slot_width;
E_in_t = zeros(size(t));

for m = 1:N_modes
    t_center = (m - 1) * slot_width;
    % Alternate amplitudes slightly or keep equal to track each mode
    amp = 1.0 - 0.1 * mod(m, 2); 
    E_in_t = E_in_t + amp * exp(-4 * log(2) * ((t - t_center) / tau_p).^2);
end

% --- 3. Propagate Through M Repeated Memory Stages ---
E_current_t = E_in_t;
stage_outputs = cell(1, M_stages);

for s = 1:M_stages
    E_w = fftshift(fft(ifftshift(E_current_t)));
    E_out_w = E_w .* H_omega;
    E_out_t = fftshift(ifft(ifftshift(E_out_w)));
    
    % Add additive white Gaussian noise (spontaneous emission / detector noise)
    if add_noise
        sig_power = mean(abs(E_in_t).^2);
        noise_std = sqrt(sig_power / (10^(snr_db/10)));
        noise = (noise_std / sqrt(2)) * (randn(size(t)) + 1i * randn(size(t)));
        E_out_t = E_out_t + noise;
    end
    
    stage_outputs{s} = E_out_t;
    E_current_t = E_out_t; % Feed output into the next memory stage
end

% --- 4. Plotting ---
figure('Name', 'Multimode AFC with Noise & Repeated Stages', 'Position', [120, 120, 950, 500]);
theme('light')

subplot(M_stages + 1, 1, 1);
plot(t / t_echo, abs(E_in_t).^2, 'k', 'LineWidth', 1.4);
grid on; box on;
ylabel('Input |E|^2');
title(sprintf('Input Multimode Train (N_{modes} = %d)', N_modes));
xlim([-0.15, M_stages + 1.2]);

for s = 1:M_stages
    subplot(M_stages + 1, 1, s + 1);
    plot(t / t_echo, abs(stage_outputs{s}).^2, 'b', 'LineWidth', 1.3);
    grid on; box on;
    ylabel(sprintf('Stage %d |E|^2', s));
    if s == M_stages
        xlabel('Time, t / (2\pi/\Delta)');
    end
    xlim([-0.15, M_stages + 1.2]);
    title(sprintf('After Memory Stage %d (SNR = %d dB, Jitter = %.2f\\Delta)', ...
        s, snr_db, tooth_jitter * add_noise));
end