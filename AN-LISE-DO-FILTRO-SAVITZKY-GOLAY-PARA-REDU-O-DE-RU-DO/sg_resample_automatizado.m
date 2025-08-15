% Parâmetros de entrada
Nppc_values = [64, 128, 256, 512];
M_values = [2, 3, 4, 5];
F_values = [5, 7, 9, 11];
SNR_values = [30, 40, 50, 60];
A_values = [0.01, 0.02, 0.05];
num_runs = 100;
%testar o 3 17 5x melhor
%fazer uma aplicação de derivada para o SG. pegar um seno e fazer o valor
%ideal, colocar ruído e o derivador. comparar com outro derivador.
% Inicializa estrutura para armazenar resultados
results = struct();
idx = 1;

for Nppc = Nppc_values
    for M = M_values
        for F = F_values
            if mod(F, 2) == 0 || F <= M + 1 || F >= 12*Nppc
                continue;
            end

            for SNR = SNR_values
                for A = A_values

                    EQM_values = zeros(1, num_runs);
                    EQM1_values = zeros(1, num_runs);

                    for run = 1:num_runs
                        [EQM_values(run), EQM1_values(run)] = sg_resample(Nppc, M, F, SNR, A);
                    end

                    results(idx).Nppc = Nppc;
                    results(idx).M = M;
                    results(idx).F = F;
                    results(idx).SNR = SNR;
                    results(idx).A = A;
                    results(idx).EQM_mean = mean(EQM_values);
                    results(idx).EQM_1 = max(EQM_values);
                    idx = idx + 1;

                end
            end
        end
    end
end

% Salvar resultados
save('eqm_results.mat', 'results');

% Converter em tabela
T = struct2table(results);
T = sortrows(T, {'SNR', 'Nppc', 'A', 'M', 'F'});

% Salvar CSVs
writetable(T, 'eqm_summary.csv');

% Filtra os casos com erro baixo
T_baixo_erro = T(T.EQM_mean < 0.01, :);
writetable(T_baixo_erro, 'eqm_summary_baixo_erro.csv');
