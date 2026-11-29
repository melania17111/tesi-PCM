function [d_plane] = compute_d_plane(N_max, theta, phi)
    theta = theta(:);
    phi = phi(:);
    L = length(theta);
    d_plane = zeros(L, (N_max+1)^2);
    
    cos_th = cos(theta).';
    idx = 0;

    for n = 0:N_max
        % Pnm_all = legendre(n, cos_th);
        % 
        for m = -n:n
        %     Pnm = Pnm_all(abs(m)+1, :).';
        %     Nnm = sqrt((2*n+1)*factorial(n-abs(m)) / (4*pi*factorial(n+abs(m))));
        % 
        %     Ynm = Nnm .* Pnm .* exp(1i * abs(m) * phi);
        %     if m < 0
        %         Ynm = (-1)^m * conj(Ynm);
        %     end
            
            Ynm = harmonicY(n, m, theta, phi, 'type', 'complex', 'phase', false);
            idx = idx + 1;
            d_plane(:, idx) = 4*pi * (1i^n) * conj(Ynm);
            %d_plane(:, idx) = conj(Ynm);
        end
    end
end