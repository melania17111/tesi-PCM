%% checkerboard test
% la struttura è circa quella del main

N_max = 3;
M = (N_max+1)^2;
SNR = 20;
eta = 2;
r = 0.04;
fs = 16000;
c = 343;
Q_diff = 30;

theta3 = pi/2;
phi3 = pi/4;
theta2 = pi/2;
phi2 = -pi/3;
theta1 = pi/4;
phi1 = pi;
T = linspace(0, 180, 400);
F = linspace(100, 4000, 400);
alpha = zeros(length(F), length(T), M);
correct = 0;

d1 = compute_d_plane(N_max, theta1, phi1);
d2 = compute_d_plane(N_max, theta2, phi2);
d3 = compute_d_plane(N_max, theta3, phi3);

f = ceil((1:length(F)) / (length(F) / 10));
t = ceil((1:length(T)) / (length(T) / 10));

mask_active = mod(f(:) + t(:).', 2) == 0;
%% alpha

for i=1:length(F)
    for j=1:length(T)
        if mask_active(i,j)
            S_mag = 1;
            S1_phase = 2*pi*rand;
            S2_phase = 2*pi*rand;
            S3_phase = 2*pi*rand;
            S1 = S_mag*exp(1i*S1_phase);
            S2 = S_mag*exp(1i*S2_phase);
            S3 = S_mag*exp(1i*S3_phase);
            if T(j)<=60
                alpha(i,j,:) = S1*d1;
            elseif T(j)<=120
                alpha(i,j,:) = (S1 * d1 + S2 * d2) / sqrt(2);
            else
                alpha(i,j,:) = (S1 * d1 + S2 * d2 + S3 * d3) / sqrt(3);
            end
        end
    end

end

inactive_idx = find(~mask_active);
N_inact = length(inactive_idx);
L_tot = N_inact * Q_diff;

th_all  = acos(2*rand(L_tot, 1) - 1);
ph_all  = 2*pi * rand(L_tot, 1);
psi_all = 2*pi * rand(L_tot, 1);

D_all = compute_d_plane(N_max, th_all, ph_all) .* exp(1i * psi_all);

D_sum = squeeze(sum(reshape(D_all, N_inact, Q_diff, M), 2));
alpha_inact = (1 / sqrt(Q_diff)) * D_sum; % [N_inact x M]

alpha_2d = reshape(alpha, [], M);
alpha_2d(inactive_idx, :) = alpha_inact;
alpha = reshape(alpha_2d, length(F), length(T), M);


% noise
active_3d = repmat(mask_active, [1, 1, M]);
sigP = mean(abs(alpha(active_3d)).^2);
SNRlin = 10^(SNR/10);
noiseP = sigP / SNRlin;
noise_std = sqrt(noiseP/2);
noise = noise_std*(randn(size(alpha)) + 1i*randn(size(alpha)));
alpha = alpha + noise;

%% PCM

G_sym = zeros(length(F), length(T), N_max+1);
G_norm = zeros(length(F), length(T), N_max+1);
G_phase = zeros(length(F), length(T), N_max+1);
G_tot = zeros(length(F), length(T), N_max+1);
G_tot_glob = zeros(length(F), length(T));

N_sup_vec = min(N_max, ceil(2*pi*r*F/c));

for n_sup = unique(N_sup_vec(:)).'
    f_idx = find(N_sup_vec == n_sup);
    n_f = length(f_idx);
    n_t = length(T);

    % Appiattisce tutti i bin (f, t) con lo stesso N_sup in [B x M]
    A_batch = reshape(alpha(f_idx, :, :), n_f * n_t, []);

    [~, G1, G2, G3, G4, G5] = PCM_vectorized(A_batch, n_sup, eta,correct);

    G_sym(f_idx, :, 1:(n_sup+1))   = reshape(G1, n_f, n_t, n_sup+1);
    G_norm(f_idx, :, 1:(n_sup+1))  = reshape(G2, n_f, n_t, n_sup+1);
    G_phase(f_idx, :, 1:(n_sup+1)) = reshape(G3, n_f, n_t, n_sup+1);
    G_tot(f_idx, :, 1:(n_sup+1))   = reshape(G4, n_f, n_t, n_sup+1);
    G_tot_glob(f_idx, :)           = reshape(G5, n_f, n_t);
end

%%

figure(2)
for i=1:N_max+1
    subplot(2,2,i)
    imagesc(T, F, G_norm(:,:,i));
    axis xy;
    xlabel('T'); ylabel('F');
    colorbar;
end
sgtitle('G_{sym} for 1, 2 and 3 plane waves');

%%
figure(3)
imagesc(T, F, G_tot_glob);
axis xy;
xlabel('T'); ylabel('F');
colorbar; title('G_{tot glob}');