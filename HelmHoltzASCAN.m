%% COMPLEX GEOMETRY HELMHOLTZ ANALYSIS
%   1) Define complex EDF plate geometry (mm)
%   2) Load ux/uy stacks from EDF FE simulation
%   3) Map real geometry (mm) -> grid indices
%   4) Compute div(u) and curl(u) on the grid  ~ Helmholtz P/S proxies
%   5) Extract receiver traces of div and curl
%   6) Hilbert envelopes + peak picking + P/S energy fractions
%   7) Snapshots of div/curl at candidate times with geometry overlay

clear; clc; close all;

x_min_mm = -50;      % left plate edge
x_max_mm =  50;      % right plate edge (for info/plotting)
y_top_mm =   0;      % top surface
y_bot_mm =  35;      % bottom surface (from Andreas sketch)

% ---- Source & receiver (mm) ----
xs_mm = -21.3;  ys_mm = 0;     % source on top surface
xr_mm =  20;  yr_mm = 0;     % receiver on top surface

% ---- Crack endpoints (mm) ----
x1c_mm = -48.0;  y1c_mm =  1.5;   % near upper left
x2c_mm =  -8.2;  y2c_mm = 33.5;   % bottom intersection

% ---- Circular defects (mm) ----
C(1).xc = -40.0;  C(1).yc =  5.0;  C(1).R = 2.0;   % left, D=4 mm
C(2).xc =   0.0;  C(2).yc = 23.0;  C(2).R = 1.0;   % central, D=2 mm
C(3).xc =  25.0;  C(3).yc = 17.0;  C(3).R = 1.5;   % right big, D=3 mm
C(4).xc =  16.0;  C(4).yc = 27.0;  C(4).R = 0.7;   % right small, D=1.4 mm
C(5).xc =   0.0;  C(5).yc =  5.0;  C(5).R = 0.5;   % small central
nCirc = numel(C);

% Optional: quick geometry-only plot for sanity
figure('Color','w');
hold on; axis equal;

% Plate outline
plot([x_min_mm x_max_mm x_max_mm x_min_mm x_min_mm], ...
     [y_top_mm y_top_mm y_bot_mm y_bot_mm y_top_mm], 'k-','LineWidth',1.5);

% Source and receiver
plot(xs_mm, ys_mm, 'rs', 'MarkerFaceColor','r', 'MarkerSize',8);
text(xs_mm, ys_mm-1.0, ' Source','Color','r','HorizontalAlignment','center');

plot(xr_mm, yr_mm, 'bs', 'MarkerFaceColor','b', 'MarkerSize',8);
text(xr_mm, yr_mm-1.0, ' Receiver','Color','b','HorizontalAlignment','center');

% Crack
plot([x1c_mm x2c_mm], [y1c_mm y2c_mm], 'r-','LineWidth',2);
plot(x1c_mm, y1c_mm, 'ro','MarkerFaceColor','r','MarkerSize',5);
plot(x2c_mm, y2c_mm, 'ro','MarkerFaceColor','r','MarkerSize',5);
text(x1c_mm-3, y1c_mm+1, ' Crack','Color','r');

% Circles
theta_geo = linspace(0,2*pi,200);
for j = 1:nCirc
    xc = C(j).xc; yc = C(j).yc; R = C(j).R;
    plot(xc + R*cos(theta_geo), yc + R*sin(theta_geo), 'm-','LineWidth',1.5);
    plot(xc, yc, 'mo','MarkerFaceColor','m','MarkerSize',6);
    text(xc+R+1, yc, sprintf(' r=%.1f mm',R),'Color','m');
end

xlabel('x (mm)');
ylabel('y (mm)');
title('Complex EDF plate geometry: source, receiver and defects');
set(gca,'YDir','reverse'); % y=0 at top
grid on;
hold off;


%% STEP 1: Load ux/uy stacks from EDF FE simulation

uxFile = 'ins2000-000.dat';   % u_x
uyFile = 'ins3000-000.dat';   % u_y

[ux, dx, dy, dt]  = load_stack(uxFile); 
[uy, dx2,dy2,dt2] = load_stack(uyFile);

% Sanity check
tol = 1e-12;
assert(abs(dx-dx2)<tol && abs(dy-dy2)<tol && abs(dt-dt2)<tol, ...
    'ux/uy stacks have different grid spacing or dt.');

[Ny, Nx, Nt] = size(ux);

dx_mm = dx*1e3;
dy_mm = dy*1e3;

plateWidth_mm  = (Nx-1)*dx_mm;
plateHeight_mm = (Ny-1)*dy_mm;

fprintf('Loaded ux/uy: Nx=%d, Ny=%d, Nt=%d\n',Nx,Ny,Nt);
fprintf('dx = %.3f mm, dy = %.3f mm, dt = %.3f µs\n',...
        dx_mm, dy_mm, dt*1e6);
fprintf('Estimated plate from grid: width ≈ %.2f mm, height ≈ %.2f mm\n\n',...
        plateWidth_mm, plateHeight_mm);

% --- x,y axes in mm to match geometry ---
x_mm = x_min_mm + (0:Nx-1)*dx_mm;

% EDF stack: row 1 is BOTTOM, row Ny is TOP
y_mm = y_bot_mm - (0:Ny-1)*dy_mm;


%% STEP 2: Map geometry positions onto the grid (nearest nodes)

[~, ix_src] = min(abs(x_mm - xs_mm));
[~, iy_src] = min(abs(y_mm - ys_mm));

[~, ix_rec] = min(abs(x_mm - xr_mm));
[~, iy_rec] = min(abs(y_mm - yr_mm));

[~, ix_c1]  = min(abs(x_mm - x1c_mm));
[~, iy_c1]  = min(abs(y_mm - y1c_mm));

[~, ix_c2]  = min(abs(x_mm - x2c_mm));
[~, iy_c2]  = min(abs(y_mm - y2c_mm));

ix_circ = zeros(nCirc,1);
iy_circ = zeros(nCirc,1);
for j = 1:nCirc
    [~, ix_circ(j)] = min(abs(x_mm - C(j).xc));
    [~, iy_circ(j)] = min(abs(y_mm - C(j).yc));
end

fprintf('Grid indices:\n');
fprintf(' Source   -> ix=%d, iy=%d\n', ix_src,  iy_src);
fprintf(' Receiver -> ix=%d, iy=%d\n', ix_rec,  iy_rec);
fprintf(' Crack P1 -> ix=%d, iy=%d\n', ix_c1,   iy_c1);
fprintf(' Crack P2 -> ix=%d, iy=%d\n', ix_c2,   iy_c2);
for j = 1:nCirc
    fprintf(' Circle %d -> ix=%d, iy=%d\n', j, ix_circ(j), iy_circ(j));
end
fprintf('\n');


%% STEP 3: Compute div(u) and curl(u) over the grid

threshDiv    = 0.2;     % for div(u) peaks
threshCurl   = 0.2;     % for curl(u) peaks
pDomThresh   = 0.65;    % P/S dominance threshold
doSnapshots  = 1;       % toggle snapshots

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

    Div(:,:,it)  = dudx + dvdy;
    Curl(:,:,it) = dvdx - dudy;
end

fprintf('Done.\n\n');


%% STEP 4: Receiver traces and Hilbert envelopes

div_rec  = squeeze(Div(iy_rec,  ix_rec,  :));   
curl_rec = squeeze(Curl(iy_rec, ix_rec, :));    

t    = (0:Nt-1)' * dt;    
t_us = t * 1e6;             

div_norm  = div_rec  / max(abs(div_rec));
curl_norm = curl_rec / max(abs(curl_rec));

envDiv  = abs(hilbert(div_norm));
envCurl = abs(hilbert(curl_norm));

envDiv  = envDiv  / max(envDiv);
envCurl = envCurl / max(envCurl);

[pkDiv,  tDiv_us]  = findpeaks(envDiv,  t_us,...
    'MinPeakHeight', threshDiv,  'MinPeakDistance', 0.3);

[pkCurl, tCurl_us] = findpeaks(envCurl, t_us,...
    'MinPeakHeight', threshCurl, 'MinPeakDistance', 0.3);

fprintf('Detected div(u) peaks (P proxy): [t_us  env]\n');
disp([tDiv_us(:)  pkDiv(:)]);
fprintf('Detected curl(u) peaks (S proxy): [t_us  env]\n');
disp([tCurl_us(:) pkCurl(:)]);


%% STEP 5: Classify candidate peaks as P-dominant / S-dominant / Mixed

cand_times_us = unique([tDiv_us(:); tCurl_us(:)]);
nCand = numel(cand_times_us);

it_cand    = zeros(nCand,1);
Pfrac      = zeros(nCand,1);
Sfrac      = zeros(nCand,1);
labels_num = strings(nCand,1);

for k = 1:nCand
    [~, it] = min(abs(t_us - cand_times_us(k)));
    it_cand(k) = it;

    eP = envDiv(it)^2;
    eS = envCurl(it)^2;

    Pfrac(k) = eP / (eP + eS + eps);
    Sfrac(k) = eS / (eP + eS + eps);

    if     Pfrac(k) > pDomThresh
        labels_num(k) = "P-dominant";
    elseif Sfrac(k) > pDomThresh
        labels_num(k) = "S-dominant";
    else
        labels_num(k) = "Mixed";
    end
end

fprintf('\nNumerical classification at candidate peaks:\n');
T = table(cand_times_us, Pfrac, Sfrac, labels_num,...
    'VariableNames',{'t_us','Pfrac','Sfrac','Class'});
disp(T);


%% STEP 6: Plot receiver traces + envelopes

figure('Color','w','Name','Receiver div/curl with Hilbert envelopes');

subplot(2,1,1);
plot(t_us, div_norm, 'b', 'LineWidth', 0.8); hold on;
plot(t_us, envDiv,   'r', 'LineWidth', 1.2);
scatter(tDiv_us, pkDiv, 30, 'ko', 'filled');
grid on;
xlabel('Time (\mus)');
ylabel('Normalised amplitude');
title(sprintf('div(u) at receiver (%.1f, %.1f) mm  [P-wave]', xr_mm, yr_mm));
legend('div(u) (norm)','Envelope','Peaks','Location','best');
ylim([-1 1]);

subplot(2,1,2);
plot(t_us, curl_norm, 'k', 'LineWidth', 0.8); hold on;
plot(t_us, envCurl,   'm',   'LineWidth', 1.2);
scatter(tCurl_us, pkCurl, 30, 'co', 'filled');
grid on;
xlabel('Time (\mus)');
ylabel('Normalised amplitude');
title(sprintf('curl(u) at receiver (%.1f, %.1f) mm  [S-wave]', xr_mm, yr_mm));
legend('curl(u) (norm)','Envelope','Peaks','Location','best');
ylim([-1 1]);


%% STEP 7: Snapshots at candidate times (with geometry overlay)

if doSnapshots
    fprintf('\nShowing snapshots at candidate times (µs):\n');
    disp(cand_times_us.');

    theta = linspace(0,2*pi,200);  % for circles on snapshots

    for k = 1:nCand
        it     = it_cand(k);
        t_here = t_us(it);
        cls    = labels_num(k);

        Div_here  = Div(:,:,it);
        Curl_here = Curl(:,:,it);

        figure('Color','w','Name',sprintf('Snapshots at t = %.2f µs', t_here));

        % ---------- div(u) snapshot ----------
        subplot(2,1,1);
        imagesc(x_mm, y_mm, Div_here);
        axis image; set(gca,'YDir','reverse');   % y=0 at top (matches geometry)
        colormap(turbo); colorbar;
        xlabel('x (mm)'); ylabel('y (mm)');
        title(sprintf('div(u) at t = %.2f \\mus [P proxy]', t_here));
        hold on;

        % Vertical guide lines at source & receiver
        plot([xs_mm xs_mm],[y_top_mm y_bot_mm],'w--','LineWidth',1.0);
        plot([xr_mm xr_mm],[y_top_mm y_bot_mm],'w--','LineWidth',1.0);

        % Source & receiver markers
        plot(xs_mm, ys_mm, 'ws','MarkerFaceColor','w','MarkerSize',6);
        plot(xr_mm, yr_mm, 'ks','MarkerFaceColor','k','MarkerSize',6);

        % Crack
        plot([x1c_mm x2c_mm],[y1c_mm y2c_mm],'w-','LineWidth',1.5);

        % Circles
        for jCirc = 1:nCirc
            xc = C(jCirc).xc; yc = C(jCirc).yc; R = C(jCirc).R;
            plot(xc + R*cos(theta), yc + R*sin(theta), 'm-','LineWidth',1.0);
        end
        hold off;

        % ---------- curl(u) snapshot ----------
        subplot(2,1,2);
        imagesc(x_mm, y_mm, Curl_here);
        axis image; set(gca,'YDir','reverse');
        colormap(turbo); colorbar;
        xlabel('x (mm)'); ylabel('y (mm)');
        title(sprintf('curl(u) at t = %.2f \\mus [S proxy]', t_here));
        hold on;

        % Same overlays
        plot([xs_mm xs_mm],[y_top_mm y_bot_mm],'w--','LineWidth',1.0);
        plot([xr_mm xr_mm],[y_top_mm y_bot_mm],'w--','LineWidth',1.0);

        plot(xs_mm, ys_mm, 'ws','MarkerFaceColor','w','MarkerSize',6);
        plot(xr_mm, yr_mm, 'ks','MarkerFaceColor','k','MarkerSize',6);

        plot([x1c_mm x2c_mm],[y1c_mm y2c_mm],'w-','LineWidth',1.5);

        for jCirc = 1:nCirc
            xc = C(jCirc).xc; yc = C(jCirc).yc; R = C(jCirc).R;
            plot(xc + R*cos(theta), yc + R*sin(theta), 'm-','LineWidth',1.0);
        end
        hold off;

        sgtitle(sprintf('t = %.2f \\mus, Class = %s', t_here, cls));

    end
end

fprintf('\nFinished Helmholtz div/curl receiver analysis.\n');


%% ---- Helper functions ----

function [U, dx, dy, dt] = load_stack(fname)
    fid = fopen(fname,'r');
    assert(fid>0, 'Cannot open file %s', fname);

    dims = sscanf(fgetl(fid),'%d %d %d');
    Nx   = dims(1); Ny = dims(2); Nt = dims(3);

    spc  = sscanf(fgetl(fid),'%f %f %f');
    dx   = spc(1); dy = spc(2); dt = spc(3);

    nTot = Nx*Ny*Nt;
    data = fscanf(fid,'%f', nTot);
    fclose(fid);

    assert(numel(data)==nTot, 'File %s: expected %d values, got %d', ...
        fname, nTot, numel(data));

    data = reshape(single(data), [Nx,Ny,Nt]);  % x-major
    U    = permute(data, [2,1,3]);            % Ny x Nx x Nt
end

function gx = ddx(U, dx)
    % Central difference in x with one-sided at edges
    gx = zeros(size(U),'like',U);
    gx(:,2:end-1) = (U(:,3:end) - U(:,1:end-2)) / (2*dx);
    gx(:,1)       = (U(:,2)     - U(:,1)      ) / dx;
    gx(:,end)     = (U(:,end)   - U(:,end-1)  ) / dx;
end

function gy = ddy(U, dy)
    % Central difference in y with one-sided at edges
    gy = zeros(size(U),'like',U);
    gy(2:end-1,:) = (U(3:end,:) - U(1:end-2,:)) / (2*dy);
    gy(1,:)       = (U(2,:)     - U(1,:)      ) / dy;
    gy(end,:)     = (U(end,:)   - U(end-1,:)  ) / dy;
end
