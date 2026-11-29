% to be given: input signal, N_sup, eta

%% 
% dataset di 50 stanze, snr sempre 40, cambiano dimensioni, assorbimento e
% posizione di microfono e sorgente

%%
filename = 'dataset_50_anaechoic_rooms.h5';
room_idx = 0; % indice della stanza da analizzare
group_path = sprintf('/room_%d', room_idx);

raw_rirs = h5read(filename, [group_path '/rirs']);

hoa_rirs = raw_rirs(:,:,1);

positions   = h5read(filename, [group_path '/mic_positions']); 
positions = positions(:,1);
source_pos = h5read(filename, [group_path '/source_pos']);
room_dim   = h5read(filename, [group_path '/room_dim']);
absorption  = h5readatt(filename, group_path, 'absorption');

fprintf('Stanza %d caricata correttamente: RIR di dimensione [%d x %d]\n', ...
    room_idx, size(hoa_rirs, 1), size(hoa_rirs, 2));

fs = 16000;
c = 343;

%%
%SNR = snr_db;
N_max = 3;
eta = 2;
r = 0.04;
fs = double(fs);
[source, fs_s] = audioread('LJ001-0001.wav'); %speech
source = source(1:50000);
[p, q] = rat(fs/fs_s);
source = resample(source, p, q);
source = source/(max(source));
[alpha, F, T] = compute_alpha(hoa_rirs, source, fs, N_max);
M = (N_max+1)^2;
correct = 1;

%%
nfft = 512;
audio = real(istft(alpha(:,:,1), fs, 'Window', hann(nfft), ...
    'OverlapLength', nfft/2, 'FrequencyRange', 'onesided'));

plot(audio)
%% e poi
% preallocate
G_sym = zeros(length(F),length(T), N_max+1);
G_norm = zeros(length(F),length(T), N_max+1);
G_phase = zeros(length(F),length(T), N_max+1);
G_tot = zeros(length(F),length(T), N_max+1);
G_tot_glob = zeros(length(F),length(T));

% alpha_mat_per_bin = zeros(length(F), length(T), N_max+1, 2*N_max+1);
% alpha_per_bin = zeros(1, (N_max+1)^2);
% % F x T x M
% 
% 
% % per TF bin now
% for i=1:length(F)
%     for j=1:length(T)
%         if correct == 1
%             alpha_complex = alpha_real_to_complex(alpha(i,j,:), N_sup);
%         else
%             alpha_complex = alpha;
%         end
%         [~, G1, G2, G3, G4, G5] = PCM_per_bin(alpha_mat_per_bin_complex, N_sup, eta);
% 
%         G_sym(i,j,1:numel(G1))  = reshape(G1, 1, 1, []);
%         G_norm(i,j,1:numel(G2)) = reshape(G2, 1, 1, []);
%         G_phase(i,j,1:numel(G3))= reshape(G3, 1, 1, []);
%         G_tot(i,j,1:numel(G4))  = reshape(G4, 1, 1, []);
%         G_tot_glob(i,j) = G5;
%     end
% end

N_sup_vec = min(N_max, ceil(2*pi*r*F/c));

for n_sup = unique(N_sup_vec(:)).'
    f_idx = find(N_sup_vec == n_sup);
    n_f = length(f_idx);
    n_t = length(T);

    % Appiattisce tutti i bin (f, t) con lo stesso N_sup in [B x M]
    A_batch = reshape(alpha(f_idx, :, :), n_f * n_t, []);

    [~, G1, G2, G3, G4, G5] = PCM_vectorized(A_batch, n_sup, eta, correct);

    G_sym(f_idx, :, 1:(n_sup+1))   = reshape(G1, n_f, n_t, n_sup+1);
    G_norm(f_idx, :, 1:(n_sup+1))  = reshape(G2, n_f, n_t, n_sup+1);
    G_phase(f_idx, :, 1:(n_sup+1)) = reshape(G3, n_f, n_t, n_sup+1);
    G_tot(f_idx, :, 1:(n_sup+1))   = reshape(G4, n_f, n_t, n_sup+1);
    G_tot_glob(f_idx, :)           = reshape(G5, n_f, n_t);
end
%% check

RES = [50 50];
elev = linspace(-pi/2, pi/2,RES(1)); % inclination
phi   = linspace(0, 2*pi,RES(2)); % azimuth
Ynm = zeros(M, length(elev), length(phi));

%%
idx = 1;
theta = pi/2 - elev;
[Phi, Theta] = meshgrid(phi, theta);
for n = 0:N_max
    for m = -n:n
        Ycur = harmonicY(n, m, Theta, Phi, 'type', 'real', 'phase', false);
        if m ~= 0
            Ycur = Ycur * sqrt(2);
        end
        Ynm(idx,:,:) = Ycur;
        idx = idx + 1;
    end
end
%% pseudospectrum

N_coeffs = (N_max + 1)^2;
N_grid = length(theta) * length(phi);
N_TF = length(F) * length(T);

alpha_flat = reshape(alpha, N_TF, N_coeffs);
Y_flat = reshape(Ynm, N_coeffs, N_grid);

% calcolo di p_ft per tutti i bin TF e tutte le direzioni contemporaneamente
P_ft_all = alpha_flat * conj(Y_flat);

E_tot_flat = mean(abs(P_ft_all).^2, 1);

E_tot = reshape(E_tot_flat, length(theta), length(phi));


%% plot canali e balloon totale

figure(7)
E_tot_norm = E_tot / max(E_tot(:));
plot3dBalloon(E_tot_norm, phi*180/pi, elev*180/pi, positions, 'Xlim', [0 room_dim(1)], 'Ylim', [0 room_dim(2)], 'Zlim', [0 room_dim(3)])
hold on
scatter3(source_pos(1), source_pos(2), source_pos(3), '*')

%% plot G

figure(2)
for i=1:N_max+1
    subplot(sqrt(N_max+1),sqrt(N_max+1),i)
    imagesc(T(1:end), F(1:end), G_phase(:,:,i));
    axis xy;
    xlabel('T'); ylabel('F');
    colorbar; title('G_{}');
end

% g norm droppa un sacco quando la stanza non è anecoica
% g sym molto buono
% g phase circa

%% plot G glob e confronto con spettrogramma sorgente
figure(8)
x1 = subplot(2,1,1);
imagesc(T(1:end), F(1:end), G_tot_glob);
axis xy;
xlabel('T'); ylabel('F');
%colorbar;
title('G_{tot glob}');

nfft = 512;
x2 = subplot(2,1,2);
spectrogram(source, hann(nfft), nfft/2, nfft, fs, 'yaxis');
[S, F_s, T_s] = spectrogram(source, hann(nfft), nfft/2, nfft, fs);
imagesc(T_s, F_s, 20*log10(abs(S)));
axis xy;
linkaxes([x1, x2], 'x');
title('source stft for comparison')


%% plot hoa

figure(4)
for i=1:M
    subplot(sqrt(M),sqrt(M),i)
    plot(hoa_rirs(:,i))
end
sgtitle('RIRS for each order and grade (abs)')

%% source
figure(9)
plot(source)

%%
mic_pos = positions;
