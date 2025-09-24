%cycle prefix code check

%x=[1 2 2 2 2 2 1 1 2];
%y=[3 2 1 3 0 0];
%z=cconv(x,y,9);
%disp(z);
%we should take the prefix length -->ceil(N/4)
%x1=[1 1 2 1 2 2 2 2 2];
%y1=[3 2 1 3];
%z1=conv(x1,y1);
%disp(z1);

clc;
clear all;
close all;

% System Parameters
Nfft = 64;
Nsym = 1000;
n_cp = Nfft / 4;
n_taps = 6;
n_total = Nfft + n_cp;
snr = -10:1:20;
BER = zeros(1, length(snr));

for kk = 1:length(snr)
    % Generate BPSK symbols
    x = round(rand(1, Nfft * Nsym));
    x_bpsk = 2 * x - 1;

    % OFDM Modulation
    X_sp = reshape(x_bpsk, Nfft, Nsym).';
    Xifft = sqrt(Nfft) * ifft(X_sp, Nfft, 2);
    X_cp = [Xifft(:, Nfft - n_cp + 1:end), Xifft];  

    % Channel Modeling
    h = 1 / sqrt(2) * (randn(Nsym, n_taps) + 1j * randn(Nsym, n_taps));
    Y = [];
    for ii = 1:Nsym
        Y(ii, :) = conv(X_cp(ii, :), h(ii, :));
    end
    y_ps = reshape(Y.', 1, Nsym * (n_total + n_taps - 1));

    % Add AWGN Noise
% Generate noise
    noise = 10^((-snr(kk)) / 20); % Calculate noise power based on SNR
    awgn = 1 / sqrt(2) * (randn(1, (n_total + n_taps - 1) * Nsym) + 1j * randn(1, (n_total + n_taps - 1) * Nsym)) * noise; % Generate complex AWGN

    y_tx = y_ps + awgn;

    % OFDM Demodulation and Channel Estimation
    ytx_sp = reshape(y_tx, (n_total + n_taps - 1), Nsym).';
    ytx_rcp = ytx_sp(:, n_cp + 1:Nfft + n_cp);
    Yfft = 1/sqrt(Nfft) * fft(ytx_rcp, Nfft, 2);
    hfft = fft(h, Nfft, 2);
    Y_rx = Yfft ./ hfft;

    % Demodulation and BER Calculation
    Yrx_ps = reshape(Y_rx.', 1, Nfft * Nsym);
    Y_bpsk = 2 * (real(Yrx_ps) > 0) - 1;
    %nber(kk) = sum(x_bpsk ~= Y_bpsk);
    nber(kk) = size(find(x_bpsk - Y_bpsk), 2);

end

BER = nber / (Nfft * Nsym);
SNR = 10.^(snr / 10);

%ThBerAwgn = 0.5 * erfc(sqrt(SNR));
ThBER = 0.5 * (1 - sqrt(SNR ./ (SNR + 1)));

% Display BER and Plot Results
display(nber);
semilogy(snr, BER, '*-'); hold on;
%semilogy(snr, ThBerAwgn, 'm');
semilogy(snr, ThBER, 'gh-');
xlabel('SNR in dB'); ylabel('Bit Error Rate');
%legend('Simulated BER', 'ThBerAwgn', 'ThBER');
legend("Simulated BER","ThBER");
title('BER for Rayleigh OFDM using BPSK');
hold off;






