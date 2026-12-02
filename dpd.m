0%% DPD (direct path dominance test)
% N = 3, M = 16
% Y contiene armoniche sferiche
% no coeff radiali perché le rir sono generate senza
% a(t,f) = Y(phi)^H * s * n
% phi sono le direzioni delle sorgenti
% DIR = max_theta(abs(y^T(theta)*a))^2 / (a^H * a)
% a(t,f) sono gli alpha
% serve y(theta) che è 16x1 e gli elem. sono in ordine 0,0, 1,-1, 1,0, 1,1
% ecc
% 
% 
% 
% 
% 
% 
clear all
%%
filename = 'dataset_50_rooms.h5';
room_idx = 1; % indice della stanza da analizzare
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

fs = 8000;
c = 343;
snr_db = 40;

%%
fs = double(fs);
[source, fs_s] = audioread('LJ001-0001.wav'); %speech
source = source(10000:20000);
[p, q] = rat(fs/fs_s);
source = resample(source, p, q);
source = source/(max(source));
SNR = snr_db;
N_max = 3;
M = (N_max+1)^2;
[alpha, F, T] = compute_alpha(hoa_rirs, source, fs, N_max);
correct = 1;

%%
% theta1 = pi/4;
% phi1 = pi/3;
% T = linspace(0, 40, 40);
% F = linspace(100, 2000, 80);
% alpha = zeros(length(F), length(T), M);
% d1 = compute_d_plane(N_max, theta1, phi1);
% for i=1:length(F)
%     for j=1:length(T)
%         S_mag = 1;
%         S1_phase = 2*pi*rand;
%         S1 = S_mag*exp(1i*S1_phase);
% 
%          alpha(i,j,:) = S1*d1;
%     end
% end

%%

RES = [180 180];
elev = linspace(-pi/2, pi/2,RES(1)); % inclination
phi   = linspace(0, 2*pi,RES(2)); % azimuth

theta = pi/2 - elev;
[Phi, Theta] = meshgrid(phi, theta);
grid_angles = [Phi(:), Theta(:)];
G = size(grid_angles,1);
Y_grid = zeros(G,M);
idx = 1;

for n = 0:N_max
    for m = -n:n
        Ynm = harmonicY(n, m, grid_angles(:,2), grid_angles(:,1), 'type', 'complex', 'phase', true);
        if m == 0
            Y_grid(:, idx) = real(Ynm);
        elseif m > 0
            Y_grid(:, idx) = sqrt(2) *((-1)^m) * real(Ynm);
        else
            Y_grid(:, idx) = sqrt(2) * ((-1)^m) * imag(Ynm);
        end
        idx = idx + 1;
    end
end

alpha = permute(alpha, [3, 2, 1]);

%%
a = 0.9;
threshold = a*M;

alpha_flat = reshape(alpha, M, []);

%if correct
%    alpha_flat = alpha_real_to_complex(alpha_flat.', N_max).';
%    Y_grid = conj(alpha_real_to_complex(Y_grid, N_max));
%end

%Y_flat = reshape(Y_grid, M, []);
%Y_flat = Y_flat.';


E = sum(abs(alpha_flat).^2,1) + 1e-12;
num = abs(Y_grid * alpha_flat).^2;
[max_num, angle_idx] = max(num, [], 1);

dir = 4*pi*(max_num ./ E);

keep = dir >= threshold;
doa = grid_angles(angle_idx(keep), :);

%%

vec = source_pos - positions;
phi_true   = mod(atan2(vec(2), vec(1)), 2*pi);
theta_true = pi/2 - atan2(vec(3), hypot(vec(1), vec(2)));
phi_est = median(doa(:,1));
theta_est = median(doa(:,2));

%%
fprintf('estimated -> phi: %.3f rad, theta: %.3f rad\n', phi_est, theta_est);
fprintf('error  -> phi: %f rad, theta: %f rad\n', abs(phi_true-phi_est), abs(theta_true-theta_est));