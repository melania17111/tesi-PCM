function A_complex = alpha_real_to_complex(A, N_sup)
    A_complex = zeros(size(A));
    for n = 0:N_sup
        for m = -n:n
            idx_out = n^2 + n + m + 1;
            idx_pos = n^2 + n + abs(m) + 1;
            idx_neg = n^2 + n - abs(m) + 1;
            
            if m == 0
                Y_nm = A(:, idx_pos);
            elseif m > 0
                Y_nm = (1 / sqrt(2)) .* (A(:, idx_pos) - 1i * A(:, idx_neg));
            else
                Y_nm = ((-1)^m / sqrt(2)) .* (A(:, idx_pos) + 1i * A(:, idx_neg));
            end
            A_complex(:, idx_out) = (1i^n) .* Y_nm;
        end
    end
end