% Script: buscar_melhor_filtro_eqm.m
% Objetivo: Realizar uma busca sistemática para encontrar a configuração
% de filtro SG que maximize a melhoria no EQM para a tarefa de reamostragem.

clear; clc; close all;

%% ========================================================================
%% 1. Parâmetros Fixos do Cenário de Teste
%% ========================================================================
Nppc     = 256;
SNR      = 40;     % Um cenário de ruído moderado, bom para testes.
A        = 0.05;   % Harmônicos com amplitude de 5%, um desafio razoável.
num_runs = 50;     % Reduzido para uma busca mais rápida, mas ainda robusto.

fprintf('Iniciando busca pelo melhor filtro SG para reamostragem...\n');
fprintf('Cenário de teste: Nppc=%d, SNR=%d dB, A=%.2f\n\n', Nppc, SNR, A);

%% ========================================================================
%% 2. ESPAÇO DE BUSCA: Ordens (M) e Janelas (F) a serem testadas
% A chave aqui é testar ORDENS MAIS ALTAS para preservar os harmônicos.
%% ========================================================================
M_values = [4, 6, 8, 10];
F_values = [7, 9, 11, 13, 15, 17, 21]; % Janelas pequenas a médias

% Inicializa uma estrutura para armazenar os resultados
results = struct();
idx = 1;

%% ========================================================================
%% 3. Loop de Simulação (Busca em Grade)
%% ========================================================================
for M = M_values
    for F = F_values
        
        % Pula combinações matematicamente inválidas
        if mod(F, 2) == 0 || F <= M
            continue;
        end
        
        fprintf('Testando: M=%d, F=%d ...', M, F);
        
        eqm_com_filtro_runs = zeros(1, num_runs);
        eqm_sem_filtro_runs = zeros(1, num_runs);
        
        for run = 1:num_runs
            [eqm_com_filtro_runs(run), eqm_sem_filtro_runs(run)] = ...
                run_resample_simulation(Nppc, M, F, SNR, A);
        end
        
        % Calcula a média das execuções (CORREÇÃO DO BUG)
        eqm_final_com_filtro = mean(eqm_com_filtro_runs);
        eqm_final_sem_filtro = mean(eqm_sem_filtro_runs);
        
        % Calcula a melhoria percentual
        melhoria_percent = (eqm_final_sem_filtro - eqm_final_com_filtro) / eqm_final_sem_filtro * 100;
        
        % Armazena os resultados
        results(idx).M = M;
        results(idx).F = F;
        results(idx).EQM_Sem_Filtro = eqm_final_sem_filtro;
        results(idx).EQM_Com_Filtro = eqm_final_com_filtro;
        results(idx).Melhoria_Percent = melhoria_percent;
        idx = idx + 1;
        
        fprintf(' Melhoria = %.2f%%\n', melhoria_percent);
    end
end

%% ========================================================================
%% 4. Análise Final: Encontrando a Configuração Campeã
%% ========================================================================
if isempty(fieldnames(results))
    error('Nenhuma simulação foi executada. Verifique os parâmetros de M e F.');
end

% Converte a estrutura em uma tabela para fácil manipulação
T = struct2table(results);

% ORDENA A TABELA PELA MELHORIA (DO MAIOR PARA O MENOR)
T_ordenada = sortrows(T, 'Melhoria_Percent', 'descend');

fprintf('\n\n--- BUSCA CONCLUÍDA ---\n\n');
disp('As 5 melhores configurações encontradas foram:');
disp(T_ordenada(1:5, :));


%% ========================================================================
%% Função Local de Simulação (para não abrir figuras)
%% ========================================================================
function [EQM_com_filtro, EQM_sem_filtro] = run_resample_simulation(Nppc, M, F, SNR, A)
    f1 = 59.5;
    Fs = Nppc * 60;
    Fs_hat = Nppc * f1;
    N = 12 * Nppc;
    Tx = (0:N-1) / Fs;
    
    x = (cos(2*pi*f1*Tx) + A*cos(15*2*pi*f1*Tx + pi/4) + A*cos(50*2*pi*f1*Tx + pi/3))';
    xn = awgn(x, SNR, 'measured');
    xfilt = sgolayfilt(xn, M, F);
    
    [y, ~] = resample(xfilt, Tx, Fs_hat);
    [xref, ~] = resample(x, Tx, Fs_hat);
    [xint,~] = resample(xn, Tx, Fs_hat);
    
    EQM_com_filtro = mean((xref - y).^2);
    EQM_sem_filtro = mean((xref - xint).^2);
end