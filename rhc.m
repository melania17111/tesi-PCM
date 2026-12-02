%% RHC: relative harmonic coefficients
% 
% RHC vector beta indipendente dal segnale sorgente e dipendente solo dalla
% posizione della sorgente
% beta = [1, alpha1-1/alpha00, ..., alpha nm/alpha00, .., alphaNN/alpha00]
%
% notazione del paper:
% l: time
% k: frequency
% 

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
eps = 1e-12;

%%
RES = [180 180];
elev = linspace(-pi/2, pi/2,RES(1)); % inclination
phi   = linspace(0, 2*pi,RES(2)); % azimuth

theta = pi/2 - elev;
[Phi, Theta] = meshgrid(phi, theta);
grid_angles = [Phi(:), Theta(:)];
G = size(grid_angles,1);

%%
T_win = 5;
alpha_00 = alpha(:,:,1);
alpha_nm = alpha(:,:,2:end);
PSD = movmean(alpha_nm .* conj(alpha_00), T_win, 2);
SPSD = movmean(abs(alpha_00).^2, T_win, 2);

beta_tilde = PSD ./(SPSD+eps);

gamma1 = beta_tilde(:,:,1); %1,-1
gamma2 = beta_tilde(:,:,2); %1,0
gamma3 = beta_tilde(:,:,3); %1,1

phi = atan2(real(gamma1), real(gamma3));
theta = atan2(sqrt((real(gamma1)).^2 + (real(gamma3)).^2), real(gamma2));

%%
vec = source_pos - positions;
phi_true   = mod(atan2(vec(2), vec(1)), 2*pi);
theta_true = pi/2 - atan2(vec(3), hypot(vec(1), vec(2)));

%%
idx = 1;

Y_grid = zeros(size(theta,1), size(theta,2),M-1);

for n = 1:N_max
    for m = -n:n
        Ynm = harmonicY(n, m, theta, phi, 'type', 'complex', 'phase', true);
        if m == 0
            Y_grid(:,:, idx) = real(Ynm);
        elseif m > 0
            Y_grid(:,:, idx) = sqrt(2) *((-1)^m) * real(Ynm);
        else
            Y_grid(:,:, idx) = sqrt(2) * ((-1)^m) * imag(Ynm);
        end
        idx = idx + 1;
    end
end

beta_N = 2*sqrt(pi)*Y_grid;
u = beta_N ./ (sqrt(sum(beta_N.^2, 3)) + 1e-12);
proj_norm_sq = sum(abs(beta_tilde).^2, 3) - abs(sum(conj(u) .* beta_tilde, 3)).^2;
proj_norm = sqrt(max(0, proj_norm_sq));

gamma = 0.9; % valori alti tipo 0,9 sono ok per la stanza anecoica, nella stanza riverberante va abbassato a circa 0,5
D = exp(-proj_norm);
dpd_mask = (D > gamma); % maschera dei bin che superano il test

phi_valid   = phi(dpd_mask);
theta_valid = theta(dpd_mask);

% mi sembra ok soprattutto con phi, quando ci sono riflessioni è un po'
% così così però tira fuori comunque degli angoli sensati anche se in pochi bin