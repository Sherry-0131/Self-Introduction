function out = SSScorrect1_fast(Correct)
% SSScorrect1_fast - Single Scatter Simulation (SSS) for one slice index (adapted from user's code)
% Usage:
%   out = SSScorrect1_fast(Correct)
% Inputs:
%   Correct - cell array of image slices (Correct{1..nz}), each slice is 92x92 (double or convertible)
%             Or a single 92x92 matrix (will be wrapped into cell array).
% Output:
%   out - 92x92 matrix: estimated scatter contributions for that slice index (k = 26 in original code)
%
% NOTE: This implements single-scatter integral using the same geometry and coefficients from the user's code.
%       It does NOT perform C-SSS. Tune sampling parameters (n_psi, n_theta, n_phi) for speed/accuracy.

% ----------------------------
% Parameters (keep same defaults as your original)
aa = 156;
% in your code bb = 26; you only compute for that z index
bb = 26;   % slice index to compute (1-based)
zzz = (bb - 32) * 1; % z coordinate (mm)

% Prepare Correct input: accept matrix or cell
if ~iscell(Correct)
    % if single slice provided, wrap into 64-length cell as your getintegral expected up to 64
    tmp = Correct;
    Correct = cell(1,64);
    for ii = 1:64
        Correct{ii} = double(tmp);
    end
else
    % ensure doubles
    for ii = 1:numel(Correct)
        Correct{ii} = double(Correct{ii});
    end
end

% pre-alloc output
out = zeros(aa, aa);

% sampling parameters (same or adjustable)
n_psi = 10;    % your original used 0:2*pi/10:2*pi  -> 11 samples; but we set n_psi = 10 intervals
n_theta = 20;  % used pi/20 -> 21 samples
n_phi_per_theta = 10; % used 2*theta/10 steps

% constants from your code
re2 = 7.9406e-30;
SigemaA = 2e-6;
SigemaB = 2e-6;
SigemaC = 3.95e-30;
u = 22; u1 = 28;

% loop over projection indices
for j = 1:aa
    alpha = pi * j / aa;
    Rotate = [cos(alpha), -sin(alpha); sin(alpha), cos(alpha)];
    for i = 1:aa
        beta = (i - 46.5) * pi / aa;
        % define A and B (mm)
        A = [-cos(beta)*70, sin(beta)*70, zzz];
        B = [ cos(beta)*70, sin(beta)*70, zzz];

        % rotate x,y by alpha
        A_xy = Rotate * [A(1); A(2)];
        B_xy = Rotate * [B(1); B(2)];
        A(1) = A_xy(1); A(2) = A_xy(2);
        B(1) = B_xy(1); B(2) = B_xy(2);

        % call SSS integral (single-scatter)
        out(i,j) = SSS_single(A,B,Rotate,Correct, re2, SigemaA, SigemaB, SigemaC, u, u1, n_psi, n_theta, n_phi_per_theta);
    end
    % optional save progress or display (every few j)
    if mod(j,10)==0
        fprintf('Finished column j=%d / %d\n', j, aa);
    end
end

% save result
save('out.mat','out');

end

% ----------------------------
function SI = SSS_single(A,B,Rot,Correct, re2, SigemaA, SigemaB, SigemaC, u, u1, n_psi, n_theta, n_phi_per_theta)
% Compute single-scatter integral for one LOR (A,B)
SI = 0;
% iterate psi, theta, phi with same sampling scheme
% psi in [0, 2*pi)
psi_vals = linspace(0, 2*pi, n_psi+1);
psi_vals(end) = []; % drop last duplicate
theta_vals = linspace(0, pi/2, n_theta+1);
theta_vals(end) = [];
for ip = 1:numel(psi_vals)
    psi = psi_vals(ip);
    for it = 1:numel(theta_vals)
        theta = theta_vals(it);
        % phi range: -theta to +theta
        phi_vals = linspace(-theta, theta, n_phi_per_theta+1);
        phi_vals(end) = [];
        for iphi = 1:numel(phi_vals)
            phi = phi_vals(iphi);
            Iasb = GetI_single(Correct,theta,phi,psi,A,B,Rot, re2, SigemaA, SigemaB, SigemaC, u, u1);
            % differential element approximated by grid sizes:
            dpsi = 2*pi / n_psi;
            dtheta = (pi/2) / n_theta;
            dphi = (2*theta) / n_phi_per_theta;
            SI = SI + Iasb * dpsi * dtheta * dphi;
        end
    end
end
end

% ----------------------------
function Iasb = GetI_single(Correct,theta,phi,psi,A,B,Rot, re2, SigemaA, SigemaB, SigemaC, u, u1)
% This function follows your original physics and geometry calculations.
k = 1;
l = sqrt(sum((A-B).^2)) * 1e-3; % m

% compute Ras, Rbs
if theta < pi/2
    Ras = l*cos(abs(phi)) - l*sin(abs(phi))/tan(theta);
    Rbs = abs(l*sin(phi)/sin(theta));
else
    Ras = l*cos(abs(phi)) - l*sin(abs(phi))/tan(pi-theta);
    Rbs = abs(l*sin(phi)/sin(pi-theta));
end

% compute scatter point S (mm)
V_as = [Ras*cos(phi), Ras*sin(phi)*sin(psi), Ras*sin(phi)*cos(psi)] * 1e3;
V_as_xy = Rot * [V_as(1); V_as(2)];
V_as(1) = V_as_xy(1); V_as(2) = V_as_xy(2);
S = A + V_as;

flag1 = (S(1) > -35.5) && (S(1) < 35.5);
flag2 = (S(2) > -35.5) && (S(2) < 35.5);
flag3 = (S(3) > -30)   && (S(3) < 30);

% differential cross section-like factor
P_Er_theta = 1/(2 - cos(theta));
d_SigemaC = (re2 * P_Er_theta^2) * (P_Er_theta + (1/P_Er_theta) - 1 + cos(theta)^2) / 2;

% compute path integrals and lambdas
[S_lamda_as,S_lamda_bs,S_u_as,S_u_bs,S_u1_as,S_u1_bs] = getintegral_fast(A,B,phi,psi,Correct,u,u1,Ras,Rbs,Rot);

if flag1 && flag2 && flag3
    Ia = 1 * 1 * S_lamda_as * exp(-S_u_as) * exp(-S_u1_bs) * ((SigemaA*SigemaB) / ((Ras^2)*(Rbs^2) + 1e-15)) * d_SigemaC / SigemaC;
    Ib = 1 * 1 * S_lamda_bs * exp(-S_u1_as) * exp(-S_u_bs) * ((SigemaA*SigemaB) / ((Ras^2)*(Rbs^2) + 1e-15)) * d_SigemaC / SigemaC;
    Iasb = k * (Ia + Ib);
else
    Iasb = 0;
end

end

% ----------------------------
function [S_lamda_as,S_lamda_bs,S_u_as,S_u_bs,S_u1_as,S_u1_bs] = getintegral_fast(A,B,phi,psi,Correct,u,u1,Ras,Rbs,Rot)
% This follows your original getintegral but vectorized loop parts where possible.

% delta scaling and size assumptions (as original)
delta_z = 1;
delta_x = 140/149;
delta_y = 140/149;
delta_V = [delta_x delta_y delta_z];

n = 100; % integration subdivisions along path
S_lamda_as = 0; S_lamda_bs = 0;
S_u_as = 0; S_u1_as = 0; S_u_bs = 0; S_u1_bs = 0;

% Precompute V_as, V_bs
V_as = [Ras*cos(phi), Ras*sin(phi)*sin(psi), Ras*sin(phi)*cos(psi)] * 1e3;
V_as_xy = Rot * [V_as(1); V_as(2)];
V_as(1) = V_as_xy(1); V_as(2) = V_as_xy(2);
S_point_as = A;

V_bs = S_point_as - B;

% loop along segment A->S
for t = 1:n
    S_line_as = A + (t / n) * V_as;
    S_xiuzheng = [S_line_as(1) + 70, 70 - S_line_as(2), 30 - S_line_as(3)];
    S_pix = S_xiuzheng ./ delta_V;
    flag1 = (S_line_as(1)>-35.5) && (S_line_as(1)<35.5);
    flag2 = (S_line_as(2)>-35.5) && (S_line_as(2)<35.5);
    flag3 = (S_line_as(3)>-30)   && (S_line_as(3)<30);
    if flag1 && flag2 && flag3
        floorz = floor(S_pix(3)); if floorz==0, floorz=1; end
        ceilz  = ceil(S_pix(3));
        Fig1 = Correct{floorz}; Fig2 = Correct{min(max(ceilz,1),numel(Correct))};
        I_delta = Double_linear_fast(S_pix(1), S_pix(2), S_pix(3), Fig1, Fig2);
        I_delta1 = I_delta > 0.75;
        S_lamda_as = S_lamda_as + double(I_delta1) * Ras / n;
        if I_delta < 0.3
            S_u_as  = S_u_as  + u * Ras / n;
            S_u1_as = S_u1_as + u1 * Ras / n;
        end
    end
end

% loop along segment B->S (parametric)
for t = 1:n
    S_line_bs = B + (t / n) * V_bs;
    S_bs_xiuzheng = [S_line_bs(1) + 70, 70 - S_line_bs(2), 30 - S_line_bs(3)];
    S_bs_pix = S_bs_xiuzheng ./ delta_V;
    flag1 = (S_line_bs(1)>-35.5) && (S_line_bs(1)<35.5);
    flag2 = (S_line_bs(2)>-35.5) && (S_line_bs(2)<35.5);
    flag3 = (S_line_bs(3)>-30)   && (S_line_bs(3)<30);
    if flag1 && flag2 && flag3
        floorz = floor(S_bs_pix(3)); if floorz==0, floorz=1; end
        ceilz  = ceil(S_bs_pix(3));
        Fig1 = Correct{floorz}; Fig2 = Correct{min(max(ceilz,1),numel(Correct))};
        I_delta = Double_linear_fast(S_bs_pix(1), S_bs_pix(2), S_bs_pix(3), Fig1, Fig2);
        I_delta1 = I_delta > 0.75;
        S_lamda_bs = S_lamda_bs + double(I_delta1) * Rbs / n;
        if I_delta < 0.3
            S_u_bs  = S_u_bs  + u * Rbs / n;
            S_u1_bs = S_u1_bs + u1 * Rbs / n;
        end
    end
end

end

% ----------------------------
function out = Double_linear_fast(in_x, in_y, in_z, Fig1, Fig2)
% Trilinear interpolation with robust bounds
% Note: Fig1 and Fig2 are 2D images with indices accessed as (col,row) in original code;
%       assume they are of size at least [92,92].

% clamp coordinates
nx = size(Fig1,2); ny = size(Fig1,1);

x1 = floor(in_x); x2 = ceil(in_x);
y1 = floor(in_y); y2 = ceil(in_y);
x1 = max(1,min(nx,x1)); x2 = max(1,min(nx,x2));
y1 = max(1,min(ny,y1)); y2 = max(1,min(ny,y2));

% get pixel values safely
% bilinear for Fig1
Q11 = Fig1(y1,x1);
Q12 = Fig1(y2,x1);
Q21 = Fig1(y1,x2);
Q22 = Fig1(y2,x2);
% weights
wx = (in_x - x1); wy = (in_y - y1);
% handle zero distances
if x1==x2, wx = 0; end
if y1==y2, wy = 0; end
R1 = (1-wx)*(1-wy)*Q11 + wx*(1-wy)*Q21 + (1-wx)*wy*Q12 + wx*wy*Q22;

if in_z ~= round(in_z)
    % same for Fig2
    Q11b = Fig2(y1,x1);
    Q12b = Fig2(y2,x1);
    Q21b = Fig2(y1,x2);
    Q22b = Fig2(y2,x2);
    R2 = (1-wx)*(1-wy)*Q11b + wx*(1-wy)*Q21b + (1-wx)*wy*Q12b + wx*wy*Q22b;
    % linear interp in z (assuming z between integer slices)
    z1 = floor(in_z); z2 = ceil(in_z);
    out = R1 * abs(in_z - z2) + R2 * abs(in_z - z1);
else
    out = R1;
end
end
