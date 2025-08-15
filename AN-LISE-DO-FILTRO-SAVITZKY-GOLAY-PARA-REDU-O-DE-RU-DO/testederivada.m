% TESTEDERIVADA_Revisado.m
% Comparação entre filtros diferenciadores FIR e SG derivativo

clear; clc; close all;

%% ========================================================================
%% 1. Parâmetros da Simulação
%% ========================================================================

% Parâmetros do Sinal
f1 = 60.0; % MUDANÇA: Usando frequência nominal para um teste ideal.
Nppc    = 256;                  % Pontos por ciclo de 60 Hz
Fs      = Nppc * 60;            % Taxa de amostragem (Hz)
T       = 1 / Fs;               % Período de amostragem (s)
N       = 12 * Nppc;            % Duração total do sinal (12 ciclos)
t       = (0:N-1)' / Fs;        % Vetor de tempo

% Parâmetros do Filtro SG
F = 11;     % Tamanho da janela (ímpar)
M = 3;      % Ordem do polinômio
if F <= M
    error('A janela F deve ser maior que a ordem M.');
end

% Parâmetros da Análise
SNRs = [0 10 20 30 40 50]; % Níveis de SNR para testar (dB)

%% ========================================================================
%% 2. Geração do Sinal de Referência
%% ========================================================================

% Sinal senoidal puro
x = sin(2 * pi * f1 * t);

% Derivada analítica (verdade fundamental)
dxdt_real = 2 * pi * f1 * cos(2 * pi * f1 * t);

fprintf('>> Derivada real: média abs = %.2f, máximo = %.2f\n', ...
    mean(abs(dxdt_real)), max(abs(dxdt_real)));

%% ========================================================================
%% 3. Loop de Simulação e Análise
%% ========================================================================

% Pré-alocação da matriz de resultados
num_filtros = 5; % SG, FD, CD, Lanczos, SL1
EAMs = zeros(length(SNRs), num_filtros); 

fprintf('\nIniciando simulação para %d níveis de SNR...\n', length(SNRs));

for i = 1:length(SNRs)
    SNR = SNRs(i);
    
    % Adiciona ruído branco gaussiano ao sinal
    x_wn = awgn(x, SNR, 'measured');
    
    % --- Derivada com SG ---
    % MUDANÇA: Usando a função nativa sgolay para obter os coeficientes.
    % A matriz 'g' contém os coeficientes para suavização (g(:,1)),
    % 1ª derivada (g(:,2)), 2ª derivada (g(:,3)), etc.
    % A função já inclui o fator fatorial (1! para a 1ª derivada).
    [~, g] = sgolay(M, F);
    h_SG = g(:, 2); % Coeficientes para a 1ª derivada
    dxdt_SG = conv(x_wn, h_SG, 'same') / T; % Escala pelo período de amostragem

    % --- Diferenciadores FIR Clássicos ---
    % Primeira diferença (FD) - Filtro de 2 pontos
    dxdt_FD = conv(x_wn, [1, -1], 'same') / T;
    
    % Diferença central (CD) - Filtro de 3 pontos
    dxdt_CD = conv(x_wn, [1, 0, -1]/2, 'same') / T;
    
    % Lanczos M=2 - Filtro de 5 pontos
    h_Lanczos = [0.2 0.1 0 -0.1 -0.2]';
    dxdt_Lanczos = conv(x_wn, h_Lanczos, 'same') / T;
    
    % Super Lanczos 1 (SL1) - Filtro de 5 pontos
    h_SL1 = [-1/12, 2/3, 0, -2/3, 1/12]';
    dxdt_SL1 = conv(x_wn, h_SL1, 'same') / T;
    
    % --- Cálculo do Erro Absoluto Médio (EAM) ---
    % MUDANÇA: Calculando o erro apenas na porção válida do sinal.
    % Descartamos as bordas para evitar o efeito do transiente dos filtros.
    % A largura da borda é metade do maior filtro (SG, neste caso).
    borda = (F - 1) / 2;
    valid_range = (borda + 1) : (N - borda);
    
    dxdt_real_valid = dxdt_real(valid_range);
    
    EAMs(i, :) = [
        mean(abs(dxdt_SG(valid_range) - dxdt_real_valid)), ...
        mean(abs(dxdt_FD(valid_range) - dxdt_real_valid)), ...
        mean(abs(dxdt_CD(valid_range) - dxdt_real_valid)), ...
        mean(abs(dxdt_Lanczos(valid_range) - dxdt_real_valid)), ...
        mean(abs(dxdt_SL1(valid_range) - dxdt_real_valid))
    ];
end

fprintf('Simulação concluída.\n\n');

%% ========================================================================
%% 4. Apresentação dos Resultados
%% ========================================================================

% Exibe a tabela de erros
VariableNames = {'SG', 'FD', 'CD', 'Lanczos', 'SL1'};
TABELA = array2table(EAMs, 'VariableNames', VariableNames);
TABELA.SNR_dB = SNRs';
TABELA = movevars(TABELA, 'SNR_dB', 'Before', 1);

disp('>> Erro Absoluto Médio (EAM) na região válida do sinal:');
disp(TABELA);

% Gráfico comparativo (escala log)
figure;
hold on; grid on;

plot_styles = {'-o', '--s', '-.^', ':*', '-d'};
colors = {'b', 'r', 'k', 'g', 'm'};

for k = 1:num_filtros
    semilogy(SNRs, EAMs(:,k), [colors{k}, plot_styles{k}], 'LineWidth', 1.5, 'MarkerSize', 8, 'DisplayName', VariableNames{k});
end

xlabel('Relação Sinal-Ruído (SNR) [dB]');
ylabel('Erro Absoluto Médio (EAM)');
title(sprintf('Comparativo de Derivadores (SG: Ordem %d, Janela %d)', M, F));
% Ou, se preferir ter controle total, mude para esta
legend('show', 'Location', 'best');
hold off;