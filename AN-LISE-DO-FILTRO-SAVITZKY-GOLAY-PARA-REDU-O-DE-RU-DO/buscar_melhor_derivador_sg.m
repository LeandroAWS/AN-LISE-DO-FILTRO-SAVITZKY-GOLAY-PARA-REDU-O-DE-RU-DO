% Script: buscar_melhor_derivador_CHIRP_CORRIGIDO.m
% Objetivo: Encontrar a melhor configuração de filtro SG para um sinal
% com frequência variável (chirp), com a base de tempo CORRIGIDA.

clear; clc; close all;

%% ========================================================================
%% 1. Parâmetros da Simulação com SINAL CHIRP
%% ========================================================================
% Parâmetros do Sinal com Frequência Variável
f_start = 55; % Frequência inicial (Hz)
f_end   = 65; % Frequência final (Hz)
Nppc    = 256;
Fs      = Nppc * 60;
T       = 1 / Fs;
N       = 12 * Nppc;
% >>>>> CORREÇÃO CRÍTICA AQUI <<<<<
t       = (0:N-1)' * T; % Tempo correto = índice * período de amostragem
% >>>>> FIM DA CORREÇÃO <<<<<
T_total = (N-1) * T;

% Geração do Sinal Chirp
freq_inst = f_start + (f_end - f_start) * (t / T_total);
phase_inst = 2 * pi * (f_start * t + (f_end - f_start) / (2 * T_total) * t.^2);
x = sin(phase_inst);

% Derivada analítica do sinal Chirp
dxdt_real = (2 * pi * freq_inst) .* cos(phase_inst);

% Parâmetros de Teste
SNR_fixed = 30;
num_runs  = 50;

fprintf('Iniciando busca pelo melhor derivador em SINAL CHIRP (versão corrigida)...\n');
fprintf('Cenário de teste: Frequência varrendo de %d a %d Hz, SNR = %d dB\n\n', f_start, f_end, SNR_fixed);

%% ========================================================================
%% 2. ESPAÇO DE BUSCA: Ordens (M) e Janelas (F)
%% ========================================================================
M_values = [3,4, 5, 7, 9];
F_values = [5, 7, 9, 11, 13, 15, 17, 21, 25];

% Inicializa estrutura de resultados
results = struct();
idx = 1;

% Adiciona o Lanczos na comparação para termos uma referência direta
h_Lanczos = [0.2 0.1 0 -0.1 -0.2]';
eam_lanczos_runs = zeros(1, num_runs);

%% ========================================================================
%% 3. Loop de Simulação
%% ========================================================================
% Primeiro, calcula o erro do Lanczos para este sinal
for run = 1:num_runs
    x_wn_run = awgn(x, SNR_fixed, 'measured');
    dxdt_Lanczos = conv(x_wn_run, h_Lanczos, 'same') / T;
    
    borda_max = (max(F_values) - 1) / 2;
    valid_range_max = (borda_max + 1) : (N - borda_max);
    eam_lanczos_runs(run) = mean(abs(dxdt_Lanczos(valid_range_max) - dxdt_real(valid_range_max)));
end
EAM_Lanczos_final = mean(eam_lanczos_runs);


% Agora, o loop para o SG
for M = M_values
    for F = F_values
        if mod(F, 2) == 0 || F <= M
            continue;
        end
        fprintf('Testando: M=%d, F=%d ...', M, F);
        
        eam_sg_runs = zeros(1, num_runs);
        
        for run = 1:num_runs
            x_wn_run = awgn(x, SNR_fixed, 'measured'); % Gera novo ruído para cada run
            
            [~, g] = sgolay(M, F);
            h_SG = g(:, 2);
            dxdt_SG = conv(x_wn_run, h_SG, 'same') / T;
            
            borda = (F - 1) / 2;
            valid_range = (borda + 1) : (N - borda);
            
            eam_sg_runs(run) = mean(abs(dxdt_SG(valid_range) - dxdt_real(valid_range)));
        end
        
        eam_final = mean(eam_sg_runs);
        
        results(idx).M = M;
        results(idx).F = F;
        results(idx).EAM_SG = eam_final;
        idx = idx + 1;
        
        fprintf(' EAM = %.4f\n', eam_final);
    end
end

%% ========================================================================
%% 4. Análise Final
%% ========================================================================
T = struct2table(results);
T_ordenada = sortrows(T, 'EAM_SG', 'ascend');

fprintf('\n\n--- BUSCA CONCLUÍDA (para SINAL CHIRP, SNR=%d dB) ---\n\n', SNR_fixed);
disp('As 5 melhores configurações de filtro SG encontradas foram:');
disp(T_ordenada(1:5, :));

melhor_EAM_SG = T_ordenada.EAM_SG(1);

fprintf('\nComparação final com o filtro de Lanczos neste cenário:\n');
fprintf('  - Melhor EAM do SG: %.4f\n', melhor_EAM_SG);
fprintf('  - EAM do Lanczos:   %.4f\n', EAM_Lanczos_final);

if melhor_EAM_SG < EAM_Lanczos_final
    fprintf('>>> SUCESSO: O filtro SG superou o Lanczos no teste com frequência variável!\n');
else
    fprintf('>>> INFO: O filtro de Lanczos ainda se mostrou competitivo ou superior.\n');
end