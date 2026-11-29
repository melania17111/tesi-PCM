function [S_hat, G_sym, G_norm, G_phase, G_tot, G_tot_glob] = PCM_vectorized(A, N_sup, eta, correct)
    B = size(A, 1);
    eps_val = 1e-12;
    
    alpha_norm = zeros(B, N_sup + 1);
    S_mat      = zeros(B, N_sup + 1);

    if correct == 1
        A = alpha_real_to_complex(A, N_sup);
    end
    
    for j = 1:(N_sup + 1)
        n = j - 1;
        idx_n = (n^2 + 1) : (n + 1)^2;
        alpha_norm(:, j) = sqrt(sum(abs(A(:, idx_n)).^2, 2));
        S_mat(:, j)      = alpha_norm(:, j) / sqrt(4 * pi * (2*n + 1));
    end
    S_hat_mod = min(S_mat, [], 2);
    
    % --- Stima della fase ---
    phi_0_cand  = angle(A(:, 1));
    delta_n0    = zeros(B, N_sup + 1);
    phi_n0_cand = zeros(B, N_sup + 1);
    A_n0        = zeros(B, N_sup + 1);
    sum_nm      = zeros(B, 1);
    
    for j = 1:(N_sup + 1)
        n = j - 1;
        idx_n0 = n^2 + n + 1;
        A_n0(:, j) = A(:, idx_n0);
        
        phi_cur = angle(A_n0(:, j) * (1i^(-n)));
        n1 = wrapToPi(phi_cur - phi_0_cand);
        n2 = wrapToPi(phi_cur + pi - phi_0_cand);
        flip = abs(n1) > abs(n2);
        phi_cur(flip) = phi_cur(flip) + pi;
        
        phi_n0_cand(:, j) = phi_cur;
        delta_n0(:, j)    = min(abs(n1), abs(n2));
        
        for k = 1:j
            m = k - j;
            idx_neg_m = n^2 + n - m + 1;
            idx_pos_m = n^2 + n + m + 1;
            
            a_neg = A(:, idx_neg_m);
            a_pos = A(:, idx_pos_m);
            
            rho_nm   = conj(a_neg) ./ ((-1)^(n+m) * a_pos + eps_val);
            delta_nm = abs(log(abs(rho_nm) + eps_val));
            b        = 2 * abs(a_pos) .* abs(a_neg) ./ (abs(a_pos).^2 + abs(a_neg).^2 + eps_val);
            w_nm     = b ./ (1 + delta_nm);
            
            phi_nm = -0.5 * angle(rho_nm);
            n1 = wrapToPi(phi_nm - phi_0_cand);
            n2 = wrapToPi(phi_nm + pi - phi_0_cand);
            flip_nm = abs(n1) > abs(n2);
            phi_nm(flip_nm) = phi_nm(flip_nm) + pi;
            
            if j >= 2
                sum_nm = sum_nm + w_nm .* exp(1i * phi_nm);
            end
        end
    end
    
    w_n0   = (abs(A_n0) ./ (sum(abs(A_n0), 2) + eps_val)) .* (cos(delta_n0)).^2;
    sum_n0 = sum(w_n0 .* exp(1i * phi_n0_cand), 2);
    
    phi_est = angle(exp(1i * phi_0_cand) + sum_n0 + sum_nm);
    S_hat   = S_hat_mod .* exp(1i * phi_est);
    d_hat   = A ./ (S_hat + eps_val);
    
    % --- Calcolo residui ---
    G_sym   = zeros(B, N_sup + 1);
    G_norm  = zeros(B, N_sup + 1);
    G_phase = zeros(B, N_sup + 1);
    G_tot   = zeros(B, N_sup + 1);
    
    for j = 2:(N_sup + 1)
        n = j - 1;
        sum_num = zeros(B, 1);
        sum_den = zeros(B, 1);
        
        for k = 1:j
            m = k - j;
            d_neg = d_hat(:, n^2 + n - m + 1);
            d_pos = d_hat(:, n^2 + n + m + 1);
            
            sum_num = sum_num + abs(d_neg - (-1)^(n+m) * conj(d_pos));
            sum_den = sum_den + abs(d_neg) + abs(d_pos);
        end
        
        e_sym        = sum_num ./ (sum_den + eps_val);
        G_sym(:, j)  = exp(-eta * e_sym);
        
        e_norm       = abs(alpha_norm(:, j) ./ ((S_hat_mod + eps_val) * sqrt(4*pi*(2*n+1))) - 1);
        G_norm(:, j) = exp(-eta * e_norm);
        
        d_n0          = d_hat(:, n^2 + n + 1);
        n1            = wrapToPi(angle(d_n0) - n*pi/2);
        n2            = wrapToPi(angle(d_n0) - pi - n*pi/2);
        e_phase       = (2/pi) * min(abs(n1), abs(n2));
        G_phase(:, j) = exp(-eta * e_phase);
        
        G_tot(:, j)   = G_sym(:, j) .* G_norm(:, j) .* G_phase(:, j);
    end
    
    if N_sup > 0
        G_tot_glob = mean(G_tot(:, 2:(N_sup + 1)), 2);
    else
        G_tot_glob = G_tot(:, 1);
    end
end