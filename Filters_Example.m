%Filter requirements
Fs = 48e3;
Fpass = 10e3;
Fstop = 15e3;
NFFT = 1024;
Rp_pass = 0.4;%dB
Rp_pass_p = 0.1; % positive gain
att_stop = -60;%db
marg_check = zeros(NFFT,1);
stopband_fft = round(NFFT*Fstop/(Fs/2),0);
marg_check(1:stopband_fft) = ones(stopband_fft,1)*Rp_pass_p;
marg_check(stopband_fft+1:end) = ones(NFFT-stopband_fft,1)*att_stop;
passband_fft = round(NFFT*Fpass/(Fs/2),0);
marg_check2 = zeros(NFFT,1);
marg_check2(1:passband_fft) = ones(passband_fft,1)*-Rp_pass;
marg_check2(passband_fft+1:end) = ones(NFFT-passband_fft,1)*-1000;
% yulewalk
Fpass_in = 11e3;
Fstop_mid = 17e3;
Fstop_end = 13e3;
Yule_order = 30;
% f = [0 Fpass_in/(Fs/2) Fstop_mid/(Fs/2) Fstop_end/(Fs/2) 1];
% m = [1 1 0.1 0 0];

f = [0 Fpass_in/(Fs/2) Fstop_end/(Fs/2) 1];
m = [1 1 0 0];

[b1,a1] = yulewalk(Yule_order,f,m);
[hyu,f] = freqz(b1,a1,NFFT,Fs);
[grdly1,f] = grpdelay(b1, a1, NFFT, Fs);


% Cheby1
Cheby1_order = 7;
[b2,a2] = cheby1(Cheby1_order,Rp_pass,Fpass/(Fs/2),"low");
% a2(1) = a2(1)*1.05;
[hche,f] = freqz(b2,a2,NFFT,Fs);
[grdly2,f] = grpdelay(b2, a2, NFFT, Fs);

%butterworth
Fpass_in = 10.8e3;
butter_order = 13;
[b3,a3] = butter(butter_order,Fpass_in/(Fs/2));
[hbutt,f] = freqz(b3,a3,NFFT,Fs);
[grdly3,f] = grpdelay(b3, a3, NFFT, Fs);

%Elliptical
Fpass_in = 10e3;
ellip_order = 5;
width1 = 8; %bits
width2 = 12; %bits
[b4,a4] = ellip(ellip_order,Rp_pass,(att_stop-3)*-1,Fpass_in/(Fs/2),"low");
[hellip,f] = freqz(b4,a4,NFFT,Fs);
[grdly4,f] = grpdelay(b4, a4, NFFT, Fs);
b4q = round(b4*2^width1,0)/2^width1;
a4q = round(a4*2^width1,0)/2^width1;
[hellipq,f] = freqz(b4q,a4q,NFFT,Fs);
[grdly4q,f] = grpdelay(b4q, a4q, NFFT, Fs);
b4q2 = round(b4*2^width2,0)/2^width2;
a4q2 = round(a4*2^width2,0)/2^width2;
[hellipq2,f] = freqz(b4q2,a4q2,NFFT,Fs);
[grdly4q2,f] = grpdelay(b4q2, a4q2, NFFT, Fs);

%FIR filter
Fstop_in = 11.4e3;
fir_order = 43;
b5   = fir1(fir_order,Fstop_in/(Fs/2),'low',hanning(fir_order+1));
[hfir,f] = freqz(b5,1,NFFT,Fs);
[grdly5,f] = grpdelay(b5, 1, NFFT, Fs);

close all
figure();
f_khz = f/1e3;
% subplot(2,1,1);
ax1 = axes('Position', [0.05, 0.05, 0.9, 0.5]); % [left, bottom, width,height]
h1 = plot(f_khz,mag2db(abs(hche)));
hold on
h2 = plot(f_khz,mag2db(abs(hyu)));
h3 = plot(f_khz,mag2db(abs(hbutt)));
h4 = plot(f_khz,mag2db(abs(hellip)));
h5 = plot(f_khz,mag2db(abs(hfir)));
grid on;
%checker
h6 = plot(f_khz,marg_check,'m');
plot(f_khz,marg_check2,'m')
%labels
legend([h1 h2 h3 h4 h5 h6],'Chebyshev Filter', 'YuleWalk Filter', 'Butterworth Filter', 'Elliptical filter', 'FIR filter', 'Checker margins');
ylim([-100 .5])
xlim([0 Fs/2/1e3])
title("Filter's Frequency Response");
xlabel('Frequency (KHz)')
ylabel('Magnitude (dB)')

% subplot(2,1,2);
ax2 = axes('Position', [0.05, 0.68, 0.9, 0.3]); % [left, bottom, width,height]
h11 = plot(f_khz,mag2db(abs(hche)));
hold on
h12 = plot(f_khz,mag2db(abs(hyu)));
h13 = plot(f_khz,mag2db(abs(hbutt)));
h14 = plot(f_khz,mag2db(abs(hellip)));
h15 = plot(f_khz,mag2db(abs(hfir)));
grid on;
%checker
h6 = plot(f_khz,marg_check,'m');
plot(f_khz,marg_check2,'m')
%labels
% legend([h1 h2 h3 h4 h5 h6],'Chebychev Filter', 'YuleWalk Filter', 'Butterworth Filter', 'Elliptical filter', 'FIR filter', 'Checker margins');
ylim([-.5 .1])
xlim([0 (Fpass+1)/1e3])
title('Frequency Response Passband Ripples(Zoom)');
xlabel('Frequency (KHz)')
ylabel('Magnitude (dB)')

%%%%% Group delay analysis
figure()
title('Group Delay of the FIR Filter');
hg1 = plot(f_khz,grdly1);
hold on
hg2 = plot(f_khz,grdly2);
hg3 = plot(f_khz,grdly3);
hg4 = plot(f_khz,grdly4);
hg5 = plot(f_khz,grdly5);

grid on;
%labels
legend([hg1 hg2 hg3 hg4 hg5],'Chebyshev Filter', 'YuleWalk Filter', 'Butterworth Filter', 'Elliptical filter', 'FIR filter');
ylim([-20 50])
title('Group delay measurement');
xlabel('Frequency (KHz)')
ylabel('Group delay (samples)')

% Quantisation effect
figure()
% subplot(2,1,1);
ax1a = axes('Position', [0.05, 0.05, 0.9, 0.5]); % [left, bottom, width,height]
h111 = plot(f_khz,mag2db(abs(hellip)));
hold on
h112 = plot(f_khz,mag2db(abs(hellipq)), 'r');
h113 = plot(f_khz,mag2db(abs(hellipq2)), 'g');
grid on;
%checker
h6 = plot(f_khz,marg_check,'m');
plot(f_khz,marg_check2,'m')
%labels
legend([h111 h112 h113],'Elliptical filter', 'Elliptical filter quantised(8 bits)', 'Elliptical filter quantised(12 bits)');
ylim([-100 .5])
xlim([0 Fs/2/1e3])
title('Frequency Response Passband Ripples(Zoom)');
xlabel('Frequency (KHz)')
ylabel('Magnitude (dB)')

% subplot(2,1,2);
ax2a = axes('Position', [0.05, 0.68, 0.9, 0.3]); % [left, bottom, width,height]
h111a = plot(f_khz,mag2db(abs(hellip)));
hold on
h112a = plot(f_khz,mag2db(abs(hellipq)), 'r');
h113a = plot(f_khz,mag2db(abs(hellipq2)), 'g');
grid on;
%checker
h6 = plot(f_khz,marg_check,'m');
plot(f_khz,marg_check2,'m')
%labels
% legend([h111 h112 h113],'Elliptical filter', 'Elliptical filter quantised(8 bits)', 'Elliptical filter quantised(12 bits)');
ylim([-.5 .1])
xlim([0 (Fpass+1)/1e3])
title('Frequency Response Passband Ripples(Zoom)');
xlabel('Frequency (KHz)')
ylabel('Magnitude (dB)')
