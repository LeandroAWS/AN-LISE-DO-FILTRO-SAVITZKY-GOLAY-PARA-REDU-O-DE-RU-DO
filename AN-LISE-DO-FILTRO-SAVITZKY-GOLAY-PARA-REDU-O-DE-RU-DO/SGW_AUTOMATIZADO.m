% Parâmetros de entrada
Nppc_values = [64, 128, 256, 512];
M_values = [2, 3, 4, 5];
F_values = [5, 7, 9, 11];
SNR_values = [30, 40, 50, 60];
A_values = [0.01, 0.02, 0.05];
num_runs = 100;
% Inicializa estrutura para armazenar resultados
results = struct();
idx = 1;
for Nppc = Nppc_values
    Fs = Nppc * 60;
    N = 12 * Nppc;
    for M = M_values
        for F = F_values
            if mod(F, 2) == 0 || F <= M + 1 || F >= N
                continue; % Restrições do filtro SG
            end
            for SNR = SNR_values
                for A = A_values
                    TVE_means = zeros(1, num_runs);
                    TVE_maxs = zeros(1, num_runs);
                    for run = 1:num_runs
                        % Geração do sinal
                        t = (0:N-1)/Fs;
                        x = (cos(2*pi*60*t) + A*cos(2*pi*60*15*t + pi/4) + A*cos(2*pi*60*50*t + pi/3))';
                        xn = awgn(x, SNR);
                        % Filtro SGW com pesos Hamming
                        H = sgolay_weighted(M, F);
                        center_idx = (F + 1) / 2;
                        b = H(center_idx, :);
                        % Verificação: soma deve ser 1, mas espalhada; coef. central não pode ser dominante
                        if max(abs(b)) > 0.98 || abs(sum(b)) < 0.9
                            continue;  % Ignora filtros degenerados ou malformados
                        end
                        % Aplicação do filtro
                        ycenter = conv(xn, b, 'valid');
                        ybegin = H(end:-1:(F+3)/2, :) * xn(F:-1:1);
                        yend = H((F-1)/2:-1:1, :) * xn(end:-1:end-(F-1));
                        y = [ybegin; ycenter; yend];
                        % FFTs normalizadas
                        X_fft = fft(x) / N;
                        Y_fft = fft(y) / N;
                        valid_indices = abs(X_fft) > 1e-6;
                        TVE = abs(X_fft(valid_indices) - Y_fft(valid_indices)) ./ abs(X_fft(valid_indices)) * 100;
                        TVE_means(run) = mean(TVE);
                        TVE_maxs(run) = max(TVE);
                    end
                    % Armazena resultados
                    results(idx).Nppc = Nppc;
                    results(idx).M = M;
                    results(idx).F = F;
                    results(idx).SNR = SNR;
                    results(idx).A = A;
                    results(idx).TVE_mean = mean(TVE_means);
                    results(idx).TVE_max = mean(TVE_maxs);
                    idx = idx + 1;
                end
            end
        end
    end
end
% Salvar resultados
save('tve_results_sgw.mat', 'results');
% Tabela final
T = struct2table(results);
T = sortrows(T, {'SNR', 'Nppc', 'A', 'M', 'F'});
writetable(T, 'tve_summary_sgw.csv');
% Filtrar e salvar casos com baixo erro
T_baixo_erro = T(T.TVE_max < 1, :);
T_baixo_erro = sortrows(T_baixo_erro, {'Nppc', 'TVE_max', 'TVE_mean'});
writetable(T_baixo_erro, 'tve_summary_baixo_erro_sgw.csv');