% Script: gerar_dados_tabela_4_1.m
% Objetivo: Gerar os dados específicos para a Tabela 4.1 do TCC,
% incluindo o caso anômalo M=4, F=5.

clear; clc; close all;

%% ========================================================================
%% 1. Parâmetros Fixos da Simulação (conforme Tabela 4.1)
%% ========================================================================
Nppc     = 256;
SNR      = 40;
A        = 0.02;
num_runs = 100;  % Mantendo a robustez estatística

fprintf('Gerando dados para a Tabela 4.1...\n');
fprintf('Parâmetros fixos: Nppc=%d, SNR=%d dB, A=%.2f\n\n', Nppc, SNR, A);

%% ========================================================================
%% 2. Parâmetros a Variar (conforme Tabela 4.1)
%% ========================================================================
M_values = [2, 3, 4, 5];
F_values = [5, 7, 11];

% Pré-aloca uma matriz para guardar os resultados (NaN para casos não testados)
results_matrix = NaN(length(M_values), length(F_values));

%% ========================================================================
%% 3. Loop de Simulação
%% ========================================================================
for m_idx = 1:length(M_values)
    for f_idx = 1:length(F_values)
        M = M_values(m_idx);
        F = F_values(f_idx);

        % MUDANÇA: Verificação mais branda para permitir o caso M=4, F=5
        % Apenas pulamos casos estritamente impossíveis como F <= M.
        % A função sgolay(4,5) ainda roda e retorna o filtro identidade.
        if F <= M
            fprintf('Pulando combinação inválida: M=%d, F=%d\n', M, F);
            continue;
        end
        
        fprintf('Simulando: M=%d, F=%d ...', M, F);
        
        TVE_means_montecarlo = zeros(1, num_runs);
        
        for run = 1:num_runs
            % --- Geração do Sinal ---
            Fs = Nppc * 60;
            N = 12 * Nppc;
            t = (0:N-1)/Fs;
            x = (cos(2*pi*60*t) + A*cos(2*pi*60*15*t + pi/4) + A*cos(2*pi*60*50*t + pi/3))';
            xn = awgn(x, SNR, 'measured');

            % --- Aplicação do Filtro SG ---
            % O tratamento de bordas é necessário para ter o vetor y do mesmo tamanho
            [b, ~] = sgolay(M, F);
            ycenter = conv(xn, b((F+1)/2, :), 'valid');
            ybegin = b(end:-1:(F+3)/2, :) * xn(F:-1:1);
            yend = b((F-1)/2:-1:1, :) * xn(end:-1:end-(F-1));
            y = [ybegin; ycenter; yend];

            % --- Cálculo do TVE ---
            X_fft = fft(x) / N;
            Y_fft = fft(y) / N;
            valid_indices = abs(X_fft) > 1e-6; % Evita divisão por zero
            TVE_run = abs(X_fft(valid_indices) - Y_fft(valid_indices)) ./ abs(X_fft(valid_indices)) * 100;
            TVE_means_montecarlo(run) = mean(TVE_run);
        end
        
        % Armazena a média das 100 execuções
        results_matrix(m_idx, f_idx) = mean(TVE_means_montecarlo);
        fprintf(' TVE médio = %.4f%%\n', results_matrix(m_idx, f_idx));
    end
end

%% ========================================================================
%% 4. Apresentação dos Resultados Formatados
%% ========================================================================
fprintf('\n\n--- RESULTADOS PRONTOS PARA A TABELA 4.1 ---\n\n');
fprintf('\\begin{tabular}{c|ccc}\n');
fprintf('\\hline\n');
fprintf('\\textbf{Ordem (M)} & \\multicolumn{3}{c}{\\textbf{Tamanho da Janela (F)}} \\\\\n');
fprintf('& \\textbf{5} & \\textbf{7} & \\textbf{11} \\\\ \\hline\n');

for m_idx = 1:length(M_values)
    M = M_values(m_idx);
    fprintf('%d & %.4f & %.4f & %.4f \\\\\n', M, ...
        results_matrix(m_idx, 1), ...
        results_matrix(m_idx, 2), ...
        results_matrix(m_idx, 3));
end

fprintf('\\hline\n');
fprintf('\\end{tabular}\n');