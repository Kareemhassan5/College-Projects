%% ================================
%   i. Load and Prepare Signals, Convert stereo into mono, Getting Fs,Bw, Plotting in Freq Domain.
%   Files: Short_FM9090.wav , Short_RussianVoice.wav
% ==================================

% Load files (MATLAB returns signal + Fs)
[x1, Fs1] = audioread("Short_FM9090.wav");
[x2, Fs2] = audioread("Short_RussianVoice.wav");

fprintf("Sampling freq of FM9090: %d Hz\n", Fs1);
fprintf("Sampling freq of RussianVoice: %d Hz\n", Fs2);

% Convert each stereo signal into mono (Stereo has Left and Right Channels, Mono = Left Channel + Right Channel)
m1 = x1(:,1) + x1(:,2);
m2 = x2(:,1) + x2(:,2);

% Make sure Fs are identical
if Fs1 ~= Fs2
    error("Sampling frequencies do not match!");
end
Fs = Fs1;

%% ================================
%   STEP 2 — Zero Padding to Equal Length
% ==================================
N1 = length(m1);
N2 = length(m2);
Nmax = max(N1, N2);

m1 = [m1; zeros(Nmax - N1, 1)];
m2 = [m2; zeros(Nmax - N2, 1)];

%% ================================
%   STEP 3 — Compute and Plot Spectra in Freq Domain
% ==================================
N = length(m1);                       % Number of samples in frequency domain (m1 and m2 both are Nmax length)     
freq_axis = (-N/2 : N/2-1)*(Fs/N);    % Our axis is from negative to posative (Baseband)

M1 = fftshift(fft(m1));               % Fast Fourier Transform then shift to our axis in origin
M2 = fftshift(fft(m2));

figure;
subplot(2,1,1);
plot(freq_axis, abs(M1));
title("Spectrum of Short\_FM9090 (Mono)");
xlabel("Frequency (Hz)");
ylabel("|M1(f)|");

subplot(2,1,2);
plot(freq_axis, abs(M2));
title("Spectrum of Short\_RussianVoice (Mono)");
xlabel("Frequency (Hz)");
ylabel("|M2(f)|");

%% ================================
%   STEP 4 — Estimate Bandwidth (Threshold Method)
%   Using ONLY POSITIVE frequencies
% ==================================

% Extract positive-frequency half
halfN = floor(N/2);
freq_pos = freq_axis(halfN+1 : end);
M1_pos = abs(M1(halfN+1 : end));
M2_pos = abs(M2(halfN+1 : end));

% Threshold = 1% of peak magnitude
thresh1 = 0.01 * max(M1_pos);
thresh2 = 0.01 * max(M2_pos);

% Find indices where signal > threshold
idx1 = find(M1_pos > thresh1);
idx2 = find(M2_pos > thresh2);

% Bandwidth = highest positive freq − lowest positive freq
BW1 = freq_pos(max(idx1)) - freq_pos(min(idx1));
BW2 = freq_pos(max(idx2)) - freq_pos(min(idx2));

fprintf("\n----- POSITIVE-FREQUENCY THRESHOLD METHOD -----\n");
fprintf("FM9090  BW = %.1f Hz (%.2f kHz)\n", BW1, BW1/1000);
fprintf("Russian BW = %.1f Hz (%.2f kHz)\n", BW2, BW2/1000);


%% ============================================
%   ii. DSB-SC AM Modulator
% =============================================

% Upsample signals (increase the sampling frequency 𝐹𝑆 by 10 times by increasing the number of samples)
m1_up = interp(m1, 10);
m2_up = interp(m2, 10);

Fs_up = Fs * 10;
Ts_up = 1 / Fs_up;

N_up = length(m1_up);
n = 0:N_up-1;
t = n * Ts_up;            % t = n*Ts in discrete

fprintf("Upsampled Fs = %.1f kHz\n", Fs_up/1000);

%% Carrier frequencies (in Hz)
Fc1 = 100e3;      % FM9090 = 100 kHz
Fc2 = 155e3;      % Russian Voice = 155 kHz

%% Generate carriers
c1 = cos(2*pi*Fc1 * t);
c2 = cos(2*pi*Fc2 * t);

%% Perform DSB-SC modulation
s1 = m1_up' .* c1;   % FM9090 modulated
s2 = m2_up' .* c2;   % RussianVoice modulated

%% Construct FDM signal by summation
s_FDM = s1 + s2;

%% plotting spectrum of FDM signal
S_FDM = fftshift(fft(s_FDM));
freq_axis_up = (-N_up/2 : N_up/2-1) * (Fs_up/N_up);

figure;
plot(freq_axis_up, abs(S_FDM));
xlabel("Frequency (Hz)");
ylabel("|S_{FDM}(f)|");
title("Spectrum of FDM Signal (100 kHz + 155 kHz)");
grid on;

fprintf("DSB-SC modulation complete.\n");
fprintf("FDM signal generated.\n");


%% ============================================
%   iv. RF Stage: Band Pass Filter (BPF)
%   Centered at Fc1 = 100 kHz for station #1
% ============================================

margin = 2000;           % extra padding (2 kHz)

% Ideal passband edges
f_low_RF  = Fc1 - BW1 - margin;
f_high_RF = Fc1 + BW1 + margin;

fprintf("\nRF BPF passband: %.1f Hz --> %.1f Hz\n", f_low_RF, f_high_RF);

% Normalize frequencies (MATLAB's digital filters (IIR or FIR) do NOT accept frequencies in Hz by default.
% They expect normalized frequencies)
Fn = Fs_up / 2;   % Nyquist frequency

% Design BPF using designfilt
% Band-pass IIR filter of order 10 With lower edge = normalized f_low_RF/Fn and upper edge = normalized f_high_RF/F
RF_BPF = designfilt('bandpassiir', ...
    'FilterOrder', 10, ...
    'HalfPowerFrequency1', f_low_RF/Fn, ...
    'HalfPowerFrequency2', f_high_RF/Fn);

% Filter the FDM signal
s_RF = filtfilt(RF_BPF, s_FDM);

% Plot spectrum of RF output
S_RF = fftshift(fft(s_RF));
figure;
plot(freq_axis_up, abs(S_RF));
title("Spectrum After RF Band-Pass Filter (Selecting 100 kHz Station)");
xlabel("Frequency (Hz)");
ylabel("|S_{RF}(f)|");
grid on;

fprintf("RF filtering complete.\n");


%% ============================================
% v. Mixer: Downconvert RF → IF
% ============================================

F_IF = 27.5e3;           % IF frequency = 27.5 kHz 
F_LO = Fc1 + F_IF;       % 127.5 kHz local oscillator frequency (100 + 27.5)
LO = cos(2*pi*F_LO * t); 
s_IF_raw = s_RF .* LO;   % Mixer output (RF × LO)

%% --------- Plot spectrum of MIXER OUTPUT (s_IF_raw) ---------
S_IF_raw = fftshift(fft(s_IF_raw));
figure;
plot(freq_axis_up, abs(S_IF_raw));
title("Spectrum of Mixer Output (s\_IF\_raw)");
xlabel("Frequency (Hz)");
ylabel("|S_{IF\_raw}(f)|");
grid on;


%% ============================================
%   vi. IF Stage: Band Pass Filter (BPF)
%   Centered at F_IF = 27.5 kHz for station #1
% ============================================

f_low_IF  = F_IF - BW1 - margin;
f_high_IF = F_IF + BW1 + margin;

fprintf("\nIF BPF passband: %.1f Hz --> %.1f Hz\n", f_low_IF, f_high_IF);

% Design BPF using designfilt
% Band-pass IIR filter of order 10 With lower edge = normalized f_low_IF/Fn and upper edge = normalized f_high_IF/F
IF_BPF = designfilt('bandpassiir', ...
    'FilterOrder', 10, ...
    'HalfPowerFrequency1', f_low_IF/Fn, ...
    'HalfPowerFrequency2', f_high_IF/Fn);

% Filter the FDM signal
s_IF = filtfilt(IF_BPF, s_IF_raw);

% Plot spectrum of RF output
S_IF = fftshift(fft(s_IF));
figure;
plot(freq_axis_up, abs(S_IF));
title("Spectrum After IF Band-Pass Filter (Selecting 100 kHz Station)");
xlabel("Frequency (Hz)");
ylabel("|S_{IF}(f)|");
grid on;

fprintf("IF filtering complete.\n");


%% ============================================
% vii. Baseband Detection (Demodulation)
% IF → Baseband, then LPF
% ============================================

% Multiply by cos(2*pi*F_IF*t) to bring the signal from 27.5 kHz to DC
LO_bb = cos(2*pi*F_IF * t);     % Local oscillator at 27.5 kHz
s_bb_raw = s_IF .* LO_bb;       % Mix IF down to baseband

% ----- Plot spectrum before LPF -----
figure;
S_bb_raw = fftshift(fft(s_bb_raw));
plot(freq_axis_up, abs(S_bb_raw));
title("Spectrum After Baseband Mixer (Before LPF)");
xlabel("Frequency (Hz)");
ylabel("|S_{bb\_raw}(f)|");
grid on;

%% ---------- LOW-PASS FILTER ----------
% LPF to pass message BW (~10.3 kHz) and remove high-frequency components

Fpass = BW1 + 2000;    % ~12 kHz passband
Fstop = Fpass + 3000;  % ~15 kHz stopband

fprintf("\nDesigning LPF: Passband = %.1f Hz, Stopband = %.1f Hz\n", Fpass, Fstop);

BB_LPF = designfilt('lowpassiir', ...
    'FilterOrder', 10, ...
    'HalfPowerFrequency', Fpass, ...
    'SampleRate', Fs_up);

% Filter the mixed signal
m_rec_up = filtfilt(BB_LPF, s_bb_raw);

% ----- Plot spectrum after LPF -----
figure;
S_rec_up = fftshift(fft(m_rec_up));
plot(freq_axis_up, abs(S_rec_up));
title("Spectrum After LPF (Recovered Baseband Signal, Upsampled)");
xlabel("Frequency (Hz)");
ylabel("|M_{rec\_up}(f)|");
grid on;

%% ---------- DOWNSAMPLE TO ORIGINAL Fs ----------
m_rec = decimate(m_rec_up, 10);     % Downsample by 10

% Normalize to avoid clipping
m_rec = m_rec / max(abs(m_rec) + eps);

% ----- Plot recovered audio -----
figure;
t_rec = (0:length(m_rec)-1)/Fs;
plot(t_rec, m_rec);
title("Recovered Baseband Audio (Time Domain)");
xlabel("Time (seconds)");
ylabel("Amplitude");
grid on;

% ----- Play and Save audio -----
fprintf("\nPlaying recovered audio at Fs = %d Hz...\n", Fs);
sound(m_rec, Fs);
audiowrite("RecoveredStation.wav", m_rec, Fs);