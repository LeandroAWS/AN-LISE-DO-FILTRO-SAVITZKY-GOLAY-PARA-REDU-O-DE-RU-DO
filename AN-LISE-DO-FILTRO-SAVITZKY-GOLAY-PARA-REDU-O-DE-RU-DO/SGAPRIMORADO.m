function [TVE_mean, TVE_max] = SGAPRIMORADO(Nppc, M, F, SNR, A)
    % SGAPRIMORADO: filtro SG com pesos (SGW com janela Hann^2)
    close all

    Fs = Nppc * 60;
    N = 12 * Nppc;
    t = (0:N-1)/Fs;

    % Sinal original com harmônicos
    x = (cos(2*pi*60*t) + A*cos(2*pi*60*15*t + pi/4) + A*cos(2*pi*60*50*t + pi/3))';
    xn = awgn(x, SNR);

    if mod(F, 2) == 0 || F <= M || F >= N
        error('O tamanho da janela F deve ser ímpar, maior que M e menor que N.');
    end

    % Vetor de tempo centrado
    n = (-(F-1)/2:(F-1)/2)';
    
    % Matriz de Vandermonde para regressão
    V = zeros(F, M+1);
    for k = 0:M
        V(:,k+1) = n.^k;
    end

    % Janela de pesos Hann^2
    w = hann(F).^2;
    w = w / sum(w); % normaliza
    W = diag(w);    % matriz diagonal

    % Regressão ponderada
    A_mat = V' * W * V;
    B = V' * W;
    h = B(1,:) / A_mat;
    b_sgw = h * V';  % kernel filtrante SGW

    % Aplica filtro com mesma lógica do SG manual
    ycenter = conv(xn, b_sgw, 'valid');
    ybegin = b_sgw(:, end:-1:(F+3)/2) * xn(F:-1:1);
    yend = b_sgw(:, (F-1)/2:-1:1) * xn(end:-1:end-(F-1));
    y = [ybegin'; ycenter; yend'];

    % FFTs normalizadas
    X_fft = fft(x) / N;
    Y_fft = fft(y) / N;

    % Cálculo da TVE
    valid_indices = abs(X_fft) > 1e-6;
    TVE = abs(X_fft(valid_indices) - Y_fft(valid_indices)) ./ abs(X_fft(valid_indices)) * 100;

    % Resultados
    TVE_mean = mean(TVE);
    TVE_max = max(TVE);
end

% Inicializa estrutura para armazenar os resultados aprimorados
results_aprimorado = struct();
idx = 1;

for Nppc = Nppc_values
    Fs = Nppc * 60;
    N = 12 * Nppc;

    for M = M_values
        for F = F_values
            if mod(F, 2) == 0 || F <= M || F >= N
                continue;
            end

            for SNR = SNR_values
                for A = A_values

                    % Executa 100 vezes e armazena os resultados
                    TVE_means = zeros(1, num_runs);
                    TVE_maxs = zeros(1, num_runs);

                    for run = 1:num_runs
                        [tve_mean, tve_max] = SGAPRIMORADO(Nppc, M, F, SNR, A);
                        TVE_means(run) = tve_mean;
                        TVE_maxs(run) = tve_max;
                    end

                    % Armazena médias na estrutura
                    results_aprimorado(idx).Nppc = Nppc;
                    results_aprimorado(idx).M = M;
                    results_aprimorado(idx).F = F;
                    results_aprimorado(idx).SNR = SNR;
                    results_aprimorado(idx).A = A;
                    results_aprimorado(idx).TVE_mean = mean(TVE_means);
                    results_aprimorado(idx).TVE_max = mean(TVE_maxs);
                    idx = idx + 1;
                end
            end
        end
    end
end

% Salvar os dados
T_aprimorado = struct2table(results_aprimorado);
T_aprimorado = sortrows(T_aprimorado, {'SNR', 'Nppc', 'A', 'M', 'F'});

% Salvar como .mat e .csv
save('tve_results_aprimorado.mat', 'results_aprimorado');
writetable(T_aprimorado, 'tve_summary_aprimorado.csv');
