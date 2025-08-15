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
            if mod(F, 2) == 0 || F <= M + 1|| F >= N
                continue; % Pula combinações inválidas (Restricoes do filtro SG)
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

                        % Filtro SG manual
                        [b, ~] = sgolay(M, F);
                        center_idx = (F + 1) / 2;
                        ycenter = conv(xn, b(center_idx, :), 'valid');
                        ybegin = b(end:-1:(F+3)/2, :) * xn(F:-1:1);
                        yend = b((F-1)/2:-1:1, :) * xn(end:-1:end-(F-1));
                        y = [ybegin; ycenter; yend];

                        % FFTs normalizadas
                        X_fft = fft(x) / N;
                        Y_fft = fft(y) / N;

                        valid_indices = X_fft > 1e-6;
                        TVE = abs(X_fft(valid_indices) - Y_fft(valid_indices)) ./ abs(X_fft(valid_indices)) * 100;

                        TVE_means(run) = mean(TVE);
                        TVE_maxs(run) = max(TVE);
                    end

                    % Armazena as médias dos erros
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
save('tve_results_mean_only.mat', 'results');

% Converte a struct em tabela
T = struct2table(results);

% Ordena a tabela por critérios desejados
T = sortrows(T, {'SNR', 'Nppc', 'A', 'M', 'F'});
%Tord = sortrows(T,'tve_max','ascend') fazer a tabela.
% Salva como arquivo Excel (em formato CSV)
writetable(T, 'tve_summary.csv');

% Filtra os casos com TVE_max < 1%
T_baixo_erro = T(T.TVE_max < 1, :); %ver casos de 1.5 para modificação

% Ordena pela menor quantidade de Nppc
T_baixo_erro = sortrows(T_baixo_erro, {'Nppc', 'TVE_max', 'TVE_mean'});  % ordenação adicional por desempenho

% Salva a tabela filtrada e ordenada
writetable(T_baixo_erro, 'tve_summary_baixo_erro.csv');

%Criando gráfico:

% Parâmetros fixos
M_fixed = 4;
F_fixed = 5;
Nppc_list = unique(T.Nppc);
A_list = unique(T.A);

for i = 1:length(Nppc_list)
    Nppc_val = Nppc_list(i);

    for j = 1:length(A_list)
        A_val = A_list(j);

        if A_val == 0.1
            continue; % pula o valor 10%
        end

        % Filtra a tabela
        T_sub = T(T.Nppc == Nppc_val & T.M == M_fixed & T.F == F_fixed & T.A == A_val, :);
        T_sub = sortrows(T_sub, 'SNR');

        if isempty(T_sub)
            continue;
        end

        % Dados para gráfico
        snrs = T_sub.SNR;
        tve_means = T_sub.TVE_mean;
        tve_maxs = T_sub.TVE_max;
        Y = [tve_means, tve_maxs];

        % Gráfico
        figure;
        x = 1:length(snrs);
        bar(x, Y);
        xticks(x);
        xticklabels(string(snrs));
        xlabel('SNR (dB)');
        ylabel('TVE (%)');
        legend({'TVE médio', 'TVE máximo'}, 'Location', 'northwest');
        title(sprintf('Nppc = %d, A = %.2f (M = %d, F = %d)', Nppc_val, A_val, M_fixed, F_fixed));
        ylim([0 max(tve_maxs)*1.2]);
        grid on;

        % Salvar imagem
        filename = sprintf('grafico_TVE_Nppc_%d_A_%.2f.png', Nppc_val, A_val);
        exportgraphics(gcf, filename, 'Resolution', 300);
    end
end


