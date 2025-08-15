function [EQM, EQM1] = sg_resample(Nppc, M, F, SNR, A)
%SG_RESAMPLE Aplica filtro SG e calcula EQM após reamostragem
%
%   [EQM, EQM1] = sg_resample(Nppc, M, F, SNR, A)
close all;
    f1 = 59.5;
    Fs = Nppc * 60;
    Fs_hat = Nppc * f1;
    N = 12 * Nppc;
    Tx = (0:N-1) / Fs;

    % Geração do sinal com harmônicos com amplitude A
    x = (cos(2*pi*f1*Tx) + ...
         A*cos(15*2*pi*f1*Tx + pi/4) + ...
         A*cos(50*2*pi*f1*Tx + pi/3))';

    % Adiciona ruído AWGN
    xn = awgn(x, SNR, 'measured');

    % Aplica o filtro SG
    xfilt = sgolayfilt(xn, M, F);

    % Reamostragem
    [y, ~] = resample(xfilt, Tx, Fs_hat);
    [xref, ~] = resample(x, Tx, Fs_hat);
    [xint,~] = resample(xn,Tx,Fs_hat);

    % Cálculo do erro quadrático médio
    EQM = mean((xref - y).^2);
    EQM1 = mean((xref - xint).^2);
    % Plot para visualização
    Tx_hat = (0:length(y)-1)' / Fs_hat;
    figure;
    subplot(3,1,1); plot(Tx, xn); title('Sinal com ruído');
    xlabel('Tempo (s)'); ylabel('Amplitude');

    subplot(3,1,2); plot(Tx, xfilt); title('Sinal filtrado SG');
    xlabel('Tempo (s)'); ylabel('Amplitude');

    subplot(3,1,3); 
    plot(Tx_hat, y, 'b', Tx_hat, xref, 'r--');
    title('Sinal reamostrado (filt. vs original)');
    xlabel('Tempo (s)'); ylabel('Amplitude');
    legend('Filtrado', 'Original');
end


