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
N = length(m1);                       
freq_axis = (-N/2 : N/2-1)*(Fs/N);    

M1 = fftshift(fft(m1));             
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
% ==================================

halfN = floor(N/2);
freq_pos = freq_axis(halfN+1 : end);
M1_pos = abs(M1(halfN+1 : end));
M2_pos = abs(M2(halfN+1 : end));

thresh1 = 0.01 * max(M1_pos);
thresh2 = 0.01 * max(M2_pos);

idx1 = find(M1_pos > thresh1);
idx2 = find(M2_pos > thresh2);

BW1 = freq_pos(max(idx1)) - freq_pos(min(idx1));
BW2 = freq_pos(max(idx2)) - freq_pos(min(idx2));

fprintf("\n----- POSITIVE-FREQUENCY THRESHOLD METHOD -----\n");
fprintf("FM9090  BW = %.1f Hz (%.2f kHz)\n", BW1, BW1/1000);
fprintf("Russian BW = %.1f Hz (%.2f kHz)\n", BW2, BW2/1000);

%% ============================================
%   ii. DSB-SC AM Modulator
% =============================================

m1_up = interp(m1, 10);
m2_up = interp(m2, 10);

Fs_up = Fs * 10;
Ts_up = 1 / Fs_up;

N_up = length(m1_up);
n = 0:N_up-1;
t = n * Ts_up;           

fprintf("Upsampled Fs = %.1f kHz\n", Fs_up/1000);

Fc1 = 100e3;     
Fc2 = 155e3;     

c1 = cos(2*pi*Fc1 * t);
c2 = cos(2*pi*Fc2 * t);

s1 = m1_up' .* c1;
s2 = m2_up' .* c2;

s_FDM = s1 + s2;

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
%   iv. RF Stage REMOVED — to demonstrate image interference
% ============================================

fprintf("\n*** RF FILTER REMOVED — mixer will receive BOTH stations ***\n");

s_RF = s_FDM;      

S_RF = fftshift(fft(s_RF));
figure;
plot(freq_axis_up, abs(S_RF));
title("Spectrum WITHOUT RF Filter (Both Stations Enter Mixer)");
xlabel("Frequency (Hz)");
ylabel("|S_{RF}(f)|");
grid on;

fprintf("RF stage skipped. Both 100 kHz and 155 kHz carriers go into mixer.\n");

%% ============================================
%   v. Mixer: Downconvert RF → IF
% ============================================

F_IF = 27.5e3;           
F_LO = Fc1 + F_IF;       
LO = cos(2*pi*F_LO * t);

s_IF_raw = s_RF .* LO;

%% ---- PLOT ADDED: RF Mixer Output ----
figure;
S_IF_raw = fftshift(fft(s_IF_raw));
plot(freq_axis_up, abs(S_IF_raw));
title("RF Mixer Output Spectrum (No RF Filter)");
xlabel("Frequency (Hz)");
ylabel("|S_{IF\_raw}(f)|");
grid on;

%% ============================================
%   vi. IF Stage: Band-Pass Filter
% ============================================

margin = 2000;

f_low_IF  = F_IF - BW1 - margin;
f_high_IF = F_IF + BW1 + margin;

fprintf("\nIF BPF passband: %.1f Hz --> %.1f Hz\n", f_low_IF, f_high_IF);

Fn = Fs_up/2;

IF_BPF = designfilt('bandpassiir', ...
    'FilterOrder', 10, ...
    'HalfPowerFrequency1', f_low_IF/Fn, ...
    'HalfPowerFrequency2', f_high_IF/Fn);

s_IF = filtfilt(IF_BPF, s_IF_raw);

figure;
S_IF = fftshift(fft(s_IF));
plot(freq_axis_up, abs(S_IF));
title("Spectrum After IF BPF (Image and Desired Both Present)");
xlabel("Frequency (Hz)");
ylabel("|S_{IF}(f)|");
grid on;

%% ---- PLOT ADDED: IF Filter Output ----
figure;
S_IF2 = fftshift(fft(s_IF));
plot(freq_axis_up, abs(S_IF2));
title("IF Filter Output Spectrum (No RF Filter)");
xlabel("Frequency (Hz)");
ylabel("|S_{IF}(f)|");
grid on;

fprintf("IF filtering done — but image still remains.\n");

%% ============================================
%   vii. Baseband Detection
% ============================================

LO_bb = cos(2*pi*F_IF * t);
s_bb_raw = s_IF .* LO_bb;

%% ---- PLOT ADDED: IF Mixer Output Before LPF ----
figure;
S_bb_raw2 = fftshift(fft(s_bb_raw));
plot(freq_axis_up, abs(S_bb_raw2));
title("Spectrum After IF Mixer (Before LPF) — No RF Filter");
xlabel("Frequency (Hz)");
ylabel("|S_{bb\_raw}(f)|");
grid on;

%% ---------- LPF ----------
Fpass = BW1 + 2000;    
Fstop = Fpass + 3000;  

BB_LPF = designfilt('lowpassiir', ...
    'FilterOrder', 10, ...
    'HalfPowerFrequency', Fpass, ...
    'SampleRate', Fs_up);

m_rec_up = filtfilt(BB_LPF, s_bb_raw);

%% ---- PLOT ADDED: Output of LPF ----
figure;
S_LPF = fftshift(fft(m_rec_up));
plot(freq_axis_up, abs(S_LPF));
title("Spectrum After LPF (Baseband, Upsampled) — No RF Filter");
xlabel("Frequency (Hz)");
ylabel("|M_{rec\_up}(f)|");
grid on;

%% ---------- Downsample ----------
m_rec = decimate(m_rec_up, 10);
m_rec = m_rec / max(abs(m_rec) + eps);

figure;
plot((0:length(m_rec)-1)/Fs, m_rec);
title("Recovered Audio WITHOUT RF Filter (Image Interference Present)");
xlabel("Time (s)");
ylabel("Amplitude");
grid on;

fprintf("\nPlaying recovered audio WITHOUT RF filter (image present)...\n");
sound(m_rec, Fs);
audiowrite("RecoveredStation_NO_RF.wav", m_rec, Fs);