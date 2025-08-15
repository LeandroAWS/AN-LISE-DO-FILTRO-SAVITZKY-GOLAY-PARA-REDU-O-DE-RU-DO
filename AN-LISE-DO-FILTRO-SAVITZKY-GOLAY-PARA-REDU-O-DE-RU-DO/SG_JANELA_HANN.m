% Limpa o ambiente para evitar problemas de escopo
clear all;
clc;

% Parâmetros de entrada
Nppc_values = [64, 128, 256, 512];
M_values = [2, 3, 4, 5];
F_values = [5, 7, 9, 11];
SNR_values = [30, 40, 50, 60];
A_values = [0.01, 0.02, 0.05];
num_runs = 100;

% % Verifica Nppc_values
% disp('Nppc_values:');
% disp(Nppc_values);
% if ~isvector(Nppc_values) || size(Nppc_values, 1) > 1
%     error('Nppc_values deve ser um vetor linha.');
% end

% Inicializa estrutura para armazenar resultados
results = struct();
idx = 1;

% Itera sobre cada elemento de Nppc_values explicitamente
for i_Nppc = 1:length(Nppc_values)
    Nppc = Nppc_values(i_Nppc);
    disp(['Testando Nppc = ', num2str(Nppc)]);
    if ~isscalar(Nppc)
        error('Nppc não é escalar: %s', mat2str(Nppc));
    end
    Fs = Nppc * 60;
    N = 12 * Nppc;

    for M = M_values
        for F = F_values
            if mod(F, 2) == 0 || F <= M || F >= N
                continue; % Pula combinações inválidas
            end

            for SNR = SNR_values
                for A = A_values
                    TVE_means = zeros(1, num_runs);
                    TVE_maxs = zeros(1, num_runs);

                    for run = 1:num_runs
                        % Geração do sinal
                        t = (0:N-1)/Fs;
                        x = (cos(2*pi*60*t) + A*cos(2*pi*60*15*t + pi/4) + A*cos(2*pi*60*50*t + pi/3))';
                        xn = awgn(x, SNR, 'measured');

                        % Filtro SG com janela Hann² (SGW)
                        half = (F - 1) / 2;
                        n = (-half:half)';
                        V = zeros(F, M+1);
                        for k = 0:M
                            V(:,k+1) = n.^k;
                        end

                        % Janela Hann²
                        w = hann(F).^2;
                        w = w / sum(w);
                        W = diag(w);

                        % Regressão ponderada para o interior
                        % Formato correto para Savitzky-Golay: coeficientes para o valor central
                        G = pinv(V); % Pseudo-inversa de V
                        central_idx = half + 1; % Índice do ponto central
                        h = G(1, :); % Coeficientes para estimar o valor (grau 0) no ponto central
                        b_hann2 = h .* w'; % Aplica a janela Hann²
                        b_hann2 = b_hann2 / sum(b_hann2); % Normaliza para garantir que a soma seja 1

                        % Depuração dos coeficientes
                        if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                            disp(['b_hann2: ', mat2str(b_hann2)]);
                            disp(['Soma de b_hann2: ', num2str(sum(b_hann2))]);
                        end

                        % Aplica a convolução para o interior
                        ycenter = conv(xn, b_hann2, 'valid');

                        % Depuração de ycenter
                        if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                            disp(['ycenter (primeiros 5 valores): ', mat2str(ycenter(1:min(5, length(ycenter)))')]);
                        end

                        % Tratamento de bordas
                        ybegin = zeros(half, 1);
                        yend = zeros(half, 1);

                        % Bordas do início
                        for i = 1:half
                            idx_border = (-half + i - 1:half)';
                            window_size = length(idx_border);
                            V_border = zeros(window_size, M+1);
                            for k = 0:M
                                V_border(:,k+1) = idx_border.^k;
                            end

                            w_border = hann(window_size).^2;
                            w_border = w_border / sum(w_border);
                            W_border = diag(w_border);

                            % Ajustar para estimar o i-ésimo ponto da janela original
                            G_border = pinv(V_border);
                            pos_in_window = i - (i - 1); % Posição relativa na janela assimétrica
                            h_border = G_border(1, :); % Estimar o valor no início da janela
                            coeffs = h_border .* w_border';
                            coeffs = coeffs / sum(coeffs); % Normaliza

                            % Depuração de coeffs
                            if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                                disp(['i = ', num2str(i), ', coeffs: ', mat2str(coeffs)]);
                                disp(['Tamanho de coeffs: ', mat2str(size(coeffs))]);
                                xi_temp = xn(i:i+window_size-1);
                                disp(['Tamanho de xi: ', mat2str(size(xi_temp))]);
                            end

                            xi = xn(i:i+window_size-1);
                            ybegin(i) = coeffs * xi;
                        end

                        % Depuração de ybegin
                        if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                            disp(['ybegin: ', mat2str(ybegin')]);
                        end

                        % Bordas do final
                        for i = 1:half
                            idx_border = (-half:half - i)';
                            window_size = length(idx_border);
                            V_border = zeros(window_size, M+1);
                            for k = 0:M
                                V_border(:,k+1) = idx_border.^k;
                            end

                            w_border = hann(window_size).^2;
                            w_border = w_border / sum(w_border);
                            W_border = diag(w_border);

                            G_border = pinv(V_border);
                            pos_in_window = window_size; % Estimar o último ponto da janela
                            h_border = G_border(1, :); % Estimar o valor no final da janela
                            coeffs = h_border .* w_border';
                            coeffs = coeffs / sum(coeffs); % Normaliza

                            % Depuração de coeffs
                            if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                                disp(['i = ', num2str(i), ', coeffs (yend): ', mat2str(coeffs)]);
                                disp(['Tamanho de coeffs (yend): ', mat2str(size(coeffs))]);
                                xi_temp = xn(end-window_size+1-i:end-i);
                                disp(['Tamanho de xi (yend): ', mat2str(size(xi_temp))]);
                            end

                            xi = xn(end-window_size+1-i:end-i);
                            yend(i) = coeffs * xi;
                        end

                        % Depuração de yend
                        if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                            disp(['yend: ', mat2str(yend')]);
                        end

                        % Combina os resultados
                        y = [ybegin; ycenter; yend];

                        % Verifica comprimentos
                        if length(y) ~= N
                            error('Comprimento de y (%d) diferente de N (%d)', length(y), N);
                        end

                        % Plotagem para inspeção (apenas na primeira iteração)
                        if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                            figure;
                            plot(t, x, 'b-', t, y, 'r--', t, xn, 'g:');
                            legend('Sinal Original (x)', 'Sinal Filtrado (y)', 'Sinal Ruidoso (xn)');
                            xlabel('Tempo (s)');
                            ylabel('Amplitude');
                            title(['Sinal para Nppc=', num2str(Nppc), ', M=', num2str(M), ', F=', num2str(F)]);
                            grid on;
                        end

                        % FFTs normalizadas
                        X_fft = fft(x) / N;
                        Y_fft = fft(y) / N;

                        if length(X_fft) ~= length(Y_fft)
                            error('Comprimentos de X_fft e Y_fft diferentes');
                        end

                        valid_indices = abs(X_fft) > 1e-6;
                        TVE = abs(X_fft(valid_indices) - Y_fft(valid_indices)) ./ abs(X_fft(valid_indices)) * 100;

                        % Depuração do TVE
                        if i_Nppc == 1 && M == M_values(1) && F == F_values(1) && SNR == SNR_values(1) && A == A_values(1) && run == 1
                            disp(['TVE (primeiros 5 valores): ', mat2str(TVE(1:min(5, length(TVE)))')]);
                            disp(['mean(TVE): ', num2str(mean(TVE)), '%']);
                        end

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
save('tve_results_aprimorado.mat', 'results');

% Converte a struct em tabela
T = struct2table(results);

% Ordena a tabela por critérios desejados
T = sortrows(T, {'SNR', 'Nppc', 'A', 'M', 'F'});

% Salva como arquivo Excel (em formato CSV)
writetable(T, 'tve_summary_aprimorado.csv');

% Filtra os casos com TVE_max < 1%
T_baixo_erro = T(T.TVE_max < 1, :);

% Ordena pela menor quantidade de Nppc
T_baixo_erro = sortrows(T_baixo_erro, {'Nppc', 'TVE_max', 'TVE_mean'});

% Salva a tabela filtrada e ordenada
writetable(T_baixo_erro, 'tve_summary_baixo_erro_aprimorado.csv');

% Exibe resumo dos resultados
disp('Resumo dos resultados:');
disp(['Total de combinações testadas: ', num2str(idx-1)]);
disp(['Combinações com TVE_max < 1%: ', num2str(height(T_baixo_erro))]);