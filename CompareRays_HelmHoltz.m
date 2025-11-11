%% FE Helmholtz vs Ray-Theory vs EDF A-scan (Complex Geometry)
%  - Compute div/curl-based P/S arrivals at receiver (Helmholtz proxies)
%  - Compute Snell-based ray arrival times (circle, crack, backwall)
%  - Load EDF A-scan
%  - Overlay both sets of times on the same A-scan

clear; clc; close all;

%% 1) Files and geometry (mm)

uxFile   = 'ins2000-000.dat';        % u_x FE stack
uyFile   = 'ins3000-000.dat';        % u_y FE stack
ascFile  = 'ascan000-000-000.dat';   % EDF A-scan

% Plate boundaries (complex geometry)
x_min_mm = -50;  x_max_mm =  50;
y_top_mm =   0;              % top surface
y_bot_mm =  35;              % bottom surface (from sketch)

% Source & receiver on top surface
xs_mm = -21.3;  ys_mm = 0;
xr_mm =  21.3;  yr_mm = 0;

% Circle defect (use central circular defect)
xc_mm  =  0.0;  yc_mm = 23.0;
Rc_mm  =  1.0;               % 2 mm diameter

% Crack endpoints (complex geometry)
x1c_mm = -48.0; y1c_mm =  1.5;
x2c_mm =  -8.2; y2c_mm = 33.5;

% Helmholtz / classification thresholds
threshDiv  = 0.2;     % div(u) envelope threshold
threshCurl = 0.2;     % curl(u) envelope threshold
pDomThresh = 0.65;    % classification threshold (P/S-dominant)

% Material wave speeds (adjust if needed)
cP = 5900;     % [m/s] longitudinal
cS = 3230;     % [m/s] shear

%% 2) Load FE stacks (ux, uy)

[ux, dx, dy, dt]  = load_stack(uxFile);   % Ny x Nx x Nt
[uy, dx2,dy2,dt2] = load_stack(uyFile);

if abs(dx-dx2)>1e-12 || abs(dy-dy2)>1e-12 || abs(dt-dt2)>1e-12
    error('ux/uy stacks have inconsistent grid spacing or dt.');
end

[Ny, Nx, Nt] = size(ux);
dx_mm = dx*1e3;   
dy_mm = dy*1e3;

plateWidth_mm  = (Nx-1)*dx_mm;
plateHeight_mm = (Ny-1)*dy_mm;

fprintf('Loaded ux/uy: Nx=%d, Ny=%d, Nt=%d\n',Nx,Ny,Nt);
fprintf('dx=%.3f mm, dy=%.3f mm, dt=%.3f µs\n',dx_mm,dy_mm,dt*1e6);
fprintf('Estimated plate from grid: width≈%.2f mm, height≈%.2f mm\n\n', ...
    plateWidth_mm, plateHeight_mm);

% coordinate axes in mm (consistent with other complex geometry scripts)
x_mm = x_min_mm + (0:Nx-1)*dx_mm;
y_mm = y_bot_mm - (0:Ny-1)*dy_mm;

% map mm -> grid indices (nearest node)
[~, ix_src] = min(abs(x_mm - xs_mm));
[~, iy_src] = min(abs(y_mm - ys_mm));

[~, ix_rec] = min(abs(x_mm - xr_mm));
[~, iy_rec] = min(abs(y_mm - yr_mm));

fprintf('Grid indices:\n');
fprintf(' Source   -> ix=%d, iy=%d\n', ix_src, iy_src);
fprintf(' Receiver -> ix=%d, iy=%d\n\n', ix_rec, iy_rec);

%% 3) Compute div(u) and curl(u) over the grid

fprintf('Computing div(u) and curl(u) over the grid...\n');

Div  = zeros(Ny, Nx, Nt, 'single');
Curl = zeros(Ny, Nx, Nt, 'single');

for it = 1:Nt
    Ux = ux(:,:,it);
    Uy = uy(:,:,it);

    dudx = ddx(Ux, dx);
    dudy = ddy(Ux, dy);
    dvdx = ddx(Uy, dx);
    dvdy = ddy(Uy, dy);

    Div(:,:,it)  = dudx + dvdy;      % P proxy (compression)
    Curl(:,:,it) = dvdx - dudy;      % S proxy (shear)
end
fprintf('Done.\n\n');

% receiver traces of P- and S-proxies
div_rec  = squeeze(Div(iy_rec, ix_rec, :));
curl_rec = squeeze(Curl(iy_rec,ix_rec, :));

t_sim    = (0:Nt-1)' * dt;
t_sim_us = t_sim * 1e6;

% normalise both with same scale
scale = max([abs(div_rec); abs(curl_rec)]);
div_norm  = div_rec  / (scale + eps);
curl_norm = curl_rec / (scale + eps);

% envelopes
envDiv  = abs(hilbert(div_norm));
envCurl = abs(hilbert(curl_norm));

envDiv  = envDiv  / (max(envDiv)+eps);
envCurl = envCurl / (max(envCurl)+eps);

% peak picking
[pkDiv,  tDiv_us]  = findpeaks(envDiv,  t_sim_us, ...
    'MinPeakHeight',threshDiv,  'MinPeakDistance',0.3);

[pkCurl, tCurl_us] = findpeaks(envCurl, t_sim_us, ...
    'MinPeakHeight',threshCurl, 'MinPeakDistance',0.3);

fprintf('Detected div(u) peaks (P proxy): [t_us  env]\n');
disp([tDiv_us(:)  pkDiv(:)]);
fprintf('Detected curl(u) peaks (S proxy): [t_us  env]\n');
disp([tCurl_us(:) pkCurl(:)]);

% merge peak times & classify P/S proportion
cand_times_us = unique([tDiv_us(:); tCurl_us(:)]);
nC = numel(cand_times_us);

it_cand    = zeros(nC,1);
Pfrac_sim  = zeros(nC,1);
Sfrac_sim  = zeros(nC,1);
labels_sim = strings(nC,1);

for k = 1:nC
    [~, it] = min(abs(t_sim_us - cand_times_us(k)));
    it_cand(k) = it;

    eP = envDiv(it)^2;
    eS = envCurl(it)^2;

    Pfrac_sim(k) = eP / (eP + eS + eps);
    Sfrac_sim(k) = eS / (eP + eS + eps);

    if     Pfrac_sim(k) > pDomThresh
        labels_sim(k) = "P-dom (FE)";
    elseif Sfrac_sim(k) > pDomThresh
        labels_sim(k) = "S-dom (FE)";
    else
        labels_sim(k) = "Mixed (FE)";
    end
end

fprintf('\nFE div/curl-based arrivals at receiver:\n');
T_FE = table(cand_times_us, Pfrac_sim, Sfrac_sim, labels_sim,...
    'VariableNames',{'t_us','Pfrac','Sfrac','Class'});
disp(T_FE);

%% 4) Ray arrivals (Snell-style circle, crack, backwall) in THIS geometry

S_mm = [xs_mm; ys_mm];
R_mm = [xr_mm; yr_mm];
C_mm = [xc_mm; yc_mm];
A_mm = [x1c_mm; y1c_mm];
B_mm = [x2c_mm; y2c_mm];

% Specular point on crack
[Pcrack_mm, okCrack] = specular_on_segment(S_mm, R_mm, A_mm, B_mm);
if ~okCrack
    warning('Specular point lies outside crack segment – geometry check needed.');
end

% Specular point on backwall y = y_bot_mm
[Pbw_mm, okBw] = specular_on_horizontal(S_mm, R_mm, y_bot_mm);
if ~okBw
    warning('Backwall specular point computation: lambda out of [0,1].');
end

% Convert mm -> m
mm2m = 1e-3;
S = S_mm * mm2m;
R = R_mm * mm2m;
C = C_mm * mm2m;
A = A_mm * mm2m;
B = B_mm * mm2m;
Pcrack = Pcrack_mm * mm2m;
Pbw    = Pbw_mm    * mm2m;

% Distances
d_SR    = norm(R - S);                 % direct
d_SC    = norm(C - S);
d_CR    = norm(R - C);
d_SPc   = norm(Pcrack - S);
d_PcR   = norm(R - Pcrack);
d_SPbw  = norm(Pbw - S);
d_PbwR  = norm(R - Pbw);

L_circle = d_SC + d_CR;                % via circle centre
L_crack  = d_SPc + d_PcR;              % via crack specular point
L_bw     = d_SPbw + d_PbwR;            % via backwall specular point

% Define paths (same set as before, but with updated geometry)
names = [ ...
  "Direct P"
  "Direct S"
  "Circle PP"
  "Circle PS"
  "Circle SP"
  "Circle SS"
  "Crack PP"
  "Crack PS"
  "Crack SP"
  "Crack SS"
  "Backwall PP"
  "Backwall SS" ];

nPath = numel(names);
L_P   = zeros(nPath,1);
L_S   = zeros(nPath,1);

% Direct
L_P(1) = d_SR;   L_S(1) = 0;
L_P(2) = 0;      L_S(2) = d_SR;

% Circle: centre-bounce
L_P(3) = L_circle;  L_S(3) = 0;          % PP
L_P(4) = d_SC;      L_S(4) = d_CR;       % PS
L_P(5) = d_CR;      L_S(5) = d_SC;       % SP
L_P(6) = 0;         L_S(6) = L_circle;   % SS

% Crack: Snell/specular
L_P(7)  = L_crack;   L_S(7)  = 0;        % PP
L_P(8)  = d_SPc;     L_S(8)  = d_PcR;    % PS
L_P(9)  = d_PcR;     L_S(9)  = d_SPc;    % SP
L_P(10) = 0;         L_S(10) = L_crack;  % SS

% Backwall
L_P(11) = L_bw;      L_S(11)= 0;         % PP
L_P(12) = 0;         L_S(12)= L_bw;      % SS

% Times & P/S time fractions
tP        = L_P / cP;
tS        = L_S / cS;
t_ray     = tP + tS;              % [s]
t_ray_us  = t_ray * 1e6;          % [µs]

Pfrac_ray = tP ./ (t_ray + eps);
Sfrac_ray = tS ./ (t_ray + eps);

T_ray = table((1:nPath).', names(:), L_P, L_S, t_ray_us, ...
              Pfrac_ray, Sfrac_ray, ...
              'VariableNames',{'ID','Path','L_P_m','L_S_m','t_us','Pfrac','Sfrac'});

fprintf('\nRay-tracing arrivals (Snell crack + backwall + circle, complex geometry):\n');
disp(T_ray);

%% 5) LOAD EDF A-SCAN

[a_raw, tA] = load_ascan_header(ascFile);
tA_us  = tA * 1e6;
a_norm = a_raw / (max(abs(a_raw)) + eps);

envA = abs(hilbert(a_norm));
envA = envA / (max(envA) + eps);

%% 6) OVERLAY EVERYTHING ON THE A-SCAN

figure('Color','w','Name','A-scan vs FE arrivals vs ray predictions');

plot(tA_us, a_norm, 'k', 'LineWidth', 1.0); hold on;
plot(tA_us, envA,  'Color',[0 0.6 0], 'LineWidth',1.0);
grid on;
xlabel('Time (\mus)');
ylabel('Normalised amplitude');
title(sprintf('EDF A-scan with FE div/curl and ray-theory arrivals (%s)', ascFile),...
      'Interpreter','none');

yl = ylim;

%% --- Overlay FE div/curl arrivals (markers) ---
for k = 1:nC
    tk = cand_times_us(k);

    % skip if outside A-scan window
    if tk < tA_us(1) || tk > tA_us(end)
        continue;
    end

    ak = interp1(tA_us, a_norm, tk);   % amplitude at that time

    Pf = Pfrac_sim(k);
    Sf = Sfrac_sim(k);

    % colour by FE class P/S/mixed
    if Pf > 0.65
        col = [0 0 1];            % P-dominant -> blue
        mkr = 'o';
    elseif Sf > 0.65
        col = [1 0 1];            % S-dominant -> magenta
        mkr = 's';
    else
        col = [1 0 0];            % mixed -> red
        mkr = 'd';
    end

    plot(tk, ak, mkr, 'MarkerFaceColor',col, 'MarkerEdgeColor','k',...
         'MarkerSize',6);

    txt = sprintf('%s  P=%.2f, S=%.2f', labels_sim(k), Pf, Sf);
    text(tk, ak + 0.06*(yl(2)-yl(1)), txt,...
        'HorizontalAlignment','center',...
        'Color', col, 'FontSize',7);
end

%% --- Overlay ray-theory arrivals (vertical lines) ---
idx_show = 1:nPath;   % you can restrict if the plot gets too busy

for k = idx_show
    tk  = t_ray_us(k);
    Pf  = Pfrac_ray(k);
    Sf  = Sfrac_ray(k);
    lbl = T_ray.Path(k);

    if Pf > 0.65
        col = [0 0.2 1];      % P-dominant -> darker blue
    elseif Sf > 0.65
        col = [0.6 0 0.8];    % S-dominant -> purple
    else
        col = [0.8 0.3 0.1];  % mixed
    end

    plot([tk tk], yl, '--', 'Color', col, 'LineWidth', 1.0);

    ytxt = yl(1) + 0.05*(yl(2)-yl(1));
    text(tk, ytxt, lbl,...
         'HorizontalAlignment','right',...
         'VerticalAlignment','bottom',...
         'Rotation',90,...
         'Color',col, 'FontSize',7);
end

legend({'A-scan','Hilbert envelope',...
        'FE arrivals (div/curl)','Ray arrivals (Snell/backwall)'},...
        'Location','best');

hold off;

fprintf('\nDone. The A-scan now shows:\n');
fprintf('  • FE div/curl-based arrivals (markers with P,S fractions)\n');
fprintf('  • Snell/backwall/circle ray predictions (coloured vertical dashed lines)\n');

%% ================= HELPER FUNCTIONS =================

function [U, dx, dy, dt] = load_stack(fname)
% Reads ASCII stack:
%   line 1: Nx Ny Nt
%   line 2: dx dy dt  (metres, seconds)
%   then Nx*Ny*Nt scalars, x-major.
% Returns U as Ny x Nx x Nt.

fid = fopen(fname,'r');
assert(fid>0, 'Cannot open file %s', fname);

dims = sscanf(fgetl(fid),'%d %d %d');
Nx = dims(1); Ny = dims(2); Nt = dims(3);

spc = sscanf(fgetl(fid),'%f %f %f');
dx = spc(1); dy = spc(2); dt = spc(3);

nTot = Nx*Ny*Nt;
data = fscanf(fid,'%f', nTot);
fclose(fid);

assert(numel(data)==nTot, 'File %s: expected %d values, got %d',...
    fname, nTot, numel(data));

data = reshape(single(data), [Nx,Ny,Nt]);  % x-major
U    = permute(data, [2,1,3]);            % Ny x Nx x Nt
end

function gx = ddx(U, dx)
gx = zeros(size(U),'like',U);
gx(:,2:end-1) = (U(:,3:end) - U(:,1:end-2)) / (2*dx);
gx(:,1)       = (U(:,2)     - U(:,1)      ) / dx;
gx(:,end)     = (U(:,end)   - U(:,end-1)  ) / dx;
end

function gy = ddy(U, dy)
gy = zeros(size(U),'like',U);
gy(2:end-1,:) = (U(3:end,:) - U(1:end-2,:)) / (2*dy);
gy(1,:)       = (U(2,:)     - U(1,:)      ) / dy;
gy(end,:)     = (U(end,:)   - U(end-1,:)  ) / dy;
end

function [a, tA] = load_ascan_header(fname)
% EDF A-scan:
%  - skip '#' comment lines
%  - first numeric line: Ns dt ...
%  - then Ns samples, one per line
fid = fopen(fname,'r');
assert(fid>0, 'Cannot open A-scan %s', fname);

% skip comment lines
pos  = ftell(fid);
line = strtrim(fgetl(fid));
while ischar(line) && startsWith(line,'#')
    pos  = ftell(fid);
    line = strtrim(fgetl(fid));
end
if isempty(line) || any(isletter(line))
    fseek(fid,pos,'bof');
    line = strtrim(fgetl(fid));
end

nums = sscanf(line,'%f');
Ns   = nums(1);
dtA  = nums(2);   % s

a = fscanf(fid,'%f',Ns);
fclose(fid);

a  = a(:);
tA = (0:Ns-1)' * dtA;
end

%% --------- Specular reflection helpers (Snell-style) ---------

function [P, ok] = specular_on_segment(S, R, A, B)
% Find specular reflection point on segment AB for a ray from S to R.
% All inputs 2x1 vectors [x;y] in same units (mm).
% If reflection point lies on the segment and between S and mirrored R,
% ok = true, otherwise ok = false (but P is still intersection with the line).

    d = B - A;
    d_norm = norm(d);
    if d_norm < eps
        P = A; ok = false; return;
    end
    d_hat = d / d_norm;

    % Normal (rotate by +90 degrees)
    n = [-d_hat(2); d_hat(1)];

    % Reflect R across line through A with normal n
    v     = R - A;
    distN = dot(v,n);
    Rmir  = R - 2*distN*n;

    % Intersection between line S->Rmir and line A->B
    v1 = Rmir - S;  % direction S->Rmir
    M  = [v1, -d];  % 2x2
    rhs = A - S;

    if abs(det(M)) < 1e-12
        P = A; ok = false; return;
    end

    sol = M \ rhs;
    lambda = sol(1); t = sol(2);

    P = A + t*d;

    ok = (t>=0 && t<=1 && lambda>=0 && lambda<=1);
end

function [P, ok] = specular_on_horizontal(S, R, y_line)
% Specular point on a horizontal line y = y_line
% using mirror construction: reflect R across the line and intersect.
%
% Inputs: S, R : 2x1 [x;y] (mm)
%         y_line : scalar (mm)

    % Reflect R across y = y_line
    Ry   = R(2);
    Rmir = [R(1); 2*y_line - Ry];

    % Parametric line S + lambda*(Rmir - S)
    v = Rmir - S;

    if abs(v(2)) < 1e-12
        % Line is horizontal -> no intersection with horizontal backwall
        P = [NaN; NaN]; ok = false; return;
    end

    lambda = (y_line - S(2)) / v(2);
    P = S + lambda * v;

    % For our geometry, any lambda between 0 and 1 is fine
    ok = (lambda >= 0) && (lambda <= 1);
end
