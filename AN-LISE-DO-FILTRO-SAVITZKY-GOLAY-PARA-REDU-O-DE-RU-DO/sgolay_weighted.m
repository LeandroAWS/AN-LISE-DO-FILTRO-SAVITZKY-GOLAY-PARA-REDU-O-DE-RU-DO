function H = sgolay_weighted(M, F)
    % Vetor de tempo simétrico
    half = (F - 1) / 2;
    t = (-half:half)';
    
    % Monta a matriz de base polinomial
    A = zeros(F, M + 1);
    for k = 0:M
        A(:, k+1) = t.^k;
    end

    % Janela Hamming
    w = window(@hamming, F);
    W = diag(w);

    % Pré-cálculo para eficiência
    ATA_inv = (A' * W * A) \ eye(M+1);
    C = ATA_inv * A' * W;

    % Gera a matriz H com uma linha de coeficientes para cada ponto do filtro
    H = A * C;  % Resultado: F × F
end
