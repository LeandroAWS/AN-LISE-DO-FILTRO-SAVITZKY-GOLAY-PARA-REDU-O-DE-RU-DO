% Script: gerar_dados_tabela_4_2.m
% Objetivo: Gerar os dados específicos para a Tabela de resultados de EQM do TCC.

clear; clc; close all;

%% ========================================================================
%% 1. Parâmetros Fixos da Simulação (conforme Tabela)
%% ========================================================================
Nppc     = 256;
M        = 10;
F        = 15;
A        = 0.05;   % Usando um valor de A consistente com a análise anterior
num_runs = 100;    % Mantendo a robustez estatística

fprintf('Gerando dados para a Tabela de EQM...\n');
fprintf('Parâmetros fixos: Nppc=%d, M=%d, F=%d, A=%.2f\n\n', Nppc, M, F);

%% ========================================================================
%% 2. Parâmetros a Variar (conforme Tabela)
%% ========================================================================
SNR_values = [30, 40, 50, 60];

% Pré-aloca uma matriz para guardar os resultados
% Colunas: 1=EQM_sem_filtro, 2=EQM_com_filtro, 3=Melhoria
results_matrix = zeros(length(SNR_values), 3);

%% ========================================================================
%% 3. Loop de Simulação
%% ========================================================================
for snr_idx = 1:length(SNR_values)
    SNR = SNR_values(snr_idx);
    
    fprintf('Simulando: SNR=%d dB ...', SNR);
    
    eqm_com_filtro_runs = zeros(1, num_runs);
    eqm_sem_filtro_runs = zeros(1, num_runs);
    
    for run = 1:num_runs
        % Chamada da função de simulação
        % Nota: A função sg_resample original gera plots. Para rodar em
        % loop, é recomendado comentar as linhas de plotagem dentro dela.
        [eqm_com_filtro_runs(run), eqm_sem_filtro_runs(run)] = ...
            run_resample_simulation(Nppc, M, F, SNR, A);
    end
    
    % Calcula a média das 100 execuções para cada tipo de erro
    eqm_final_com_filtro = mean(eqm_com_filtro_runs);
    eqm_final_sem_filtro = mean(eqm_sem_filtro_runs);
    
    % Calcula a melhoria percentual
    melhoria_percent = (eqm_final_sem_filtro - eqm_final_com_filtro) / eqm_final_sem_filtro * 100;
    
    % Armazena os resultados finais
    results_matrix(snr_idx, 1) = eqm_final_sem_filtro;
    results_matrix(snr_idx, 2) = eqm_final_com_filtro;
    results_matrix(snr_idx, 3) = melhoria_percent;
    
    fprintf(' EQM (sem filtro) = %.4e, EQM (com filtro) = %.4e, Melhoria = %.2f%%\n', ...
        eqm_final_sem_filtro, eqm_final_com_filtro, melhoria_percent);
end

%% ========================================================================
%% 4. Apresentação dos Resultados Formatados para LaTeX
%% ========================================================================
fprintf('\n\n--- RESULTADOS PRONTOS PARA A TABELA (eqm-resultados) ---\n\n');
fprintf('\\begin{tabular}{c|ccc}\n');
fprintf('\\hline\n');
fprintf('\\textbf{SNR (dB)} & \\textbf{EQM (Sem Filtro)} & \\textbf{EQM (Com Filtro SG)} & \\textbf{Melhoria (\\%%)} \\\\ \\hline\n');

for snr_idx = 1:length(SNR_values)
    SNR = SNR_values(snr_idx);
    
    % Formata os números com vírgula decimal para o padrão ABNT
    str_sem_filtro = sprintf('%.2e', results_matrix(snr_idx, 1));
    str_com_filtro = sprintf('%.2e', results_matrix(snr_idx, 2));
    str_melhoria   = sprintf('%.2f', results_matrix(snr_idx, 3));
    
    fprintf('%d & %s & %s & %s \\\\\n', SNR, ...
        replace(str_sem_filtro, '.', ','), ...
        replace(str_com_filtro, '.', ','), ...
        replace(str_melhoria, '.', ','));
end

fprintf('\\hline\n');
fprintf('\\end{tabular}\n');


%% ========================================================================
%% Função Local de Simulação (para não abrir 400 figuras)
%% ========================================================================
function [EQM, EQM1] = run_resample_simulation(Nppc, M, F, SNR, A)
    % CÓDIGO DA SUA FUNÇÃO SG_RESAMPLE, MAS SEM OS PLOTS
    f1 = 59.5;
    Fs = Nppc * 60;
    Fs_hat = Nppc * f1;
    N = 12 * Nppc;
    Tx = (0:N-1) / Fs;
    
    x = (cos(2*pi*f1*Tx) + ...
         A*cos(15*2*pi*f1*Tx + pi/4) + ...
         A*cos(50*2*pi*f1*Tx + pi/3))';
         
    xn = awgn(x, SNR, 'measured');
    
    xfilt = sgolayfilt(xn, M, F);
    
    [y, ~] = resample(xfilt, Tx, Fs_hat);
    [xref, ~] = resample(x, Tx, Fs_hat);
    [xint,~] = resample(xn, Tx, Fs_hat);
    
    EQM = mean((xref - y).^2);
    EQM1 = mean((xref - xint).^2);
end