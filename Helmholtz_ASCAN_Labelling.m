% uxFile = 'ins2000-000.dat';   % u_x
% uyFile = 'ins3000-000.dat';   % u_y
% [ux, dx, dy, dt]  = load_stack(uxFile); 
% [uy, dx2,dy2,dt2] = load_stack(uyFile);

x_min_mm = -40;      
x_max_mm =  40;      
y_top_mm = 0;        

xs_mm = -21.2;  
ys_mm = 0;    
xr_mm =  20;  
yr_mm = 0;     

% circle defects 
xc_mm  =   0.0; 
yc_mm = 22.7;
Rc_mm  =   1.0;                 

x1c_mm = -20.0; y1c_mm = 22.7;
x2c_mm =  -8.5; y2c_mm = 27.8;

threshDiv  = 0.2;    
threshCurl = 0.2;     

pDomThresh = 0.65;

doSnapshots = 0;

[Ny, Nx, Nt] = size(ux);

dx_mm = dx*1e3;
dy_mm = dy*1e3;

plateWidth_mm  = (Nx-1)*dx_mm;
plateHeight_mm = (Ny-1)*dy_mm;

fprintf('Loaded ux/uy: Nx=%d, Ny=%d, Nt=%d\n',Nx,Ny,Nt);
fprintf('dx = %.3f mm, dy = %.3f mm, dt = %.3f µs\n', dx_mm, dy_mm, dt*1e6);
fprintf('Estimated plate: width ≈ %.2f mm, height ≈ %.2f mm\n\n',plateWidth_mm, plateHeight_mm);

x_axis_mm = linspace(x_min_mm, x_max_mm, Nx);
y_axis_mm = linspace(y_top_mm, y_top_mm + plateHeight_mm, Ny);

ix_src = round( (xs_mm - x_min_mm)/dx_mm ) + 1;
iy_src = round( (ys_mm - y_top_mm)/dy_mm ) + 1;

ix_rec = round( (xr_mm - x_min_mm)/dx_mm ) + 1;
iy_rec = round( (yr_mm - y_top_mm)/dy_mm ) + 1;

ix_c   = round( (xc_mm  - x_min_mm)/dx_mm ) + 1;
iy_c   = round( (yc_mm  - y_top_mm )/dy_mm ) + 1;

ix_c1  = round( (x1c_mm - x_min_mm)/dx_mm ) + 1;
iy_c1  = round( (y1c_mm - y_top_mm)/dy_mm ) + 1;

ix_c2  = round( (x2c_mm - x_min_mm)/dx_mm ) + 1;
iy_c2  = round( (y2c_mm - y_top_mm)/dy_mm ) + 1;

fprintf('Grid indices:\n');
fprintf(' Source   -> ix=%d, iy=%d\n', ix_src, iy_src);
fprintf(' Receiver -> ix=%d, iy=%d\n', ix_rec, iy_rec);
fprintf(' Circle   -> ix=%d, iy=%d\n', ix_c,  iy_c);
fprintf(' Crack P1 -> ix=%d, iy=%d\n', ix_c1, iy_c1);
fprintf(' Crack P2 -> ix=%d, iy=%d\n\n', ix_c2, iy_c2);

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

div_rec  = squeeze(Div(iy_rec,  ix_rec,  :));   
curl_rec = squeeze(Curl(iy_rec, ix_rec, :));    

t    = (0:Nt-1)' * dt;    
t_us = t * 1e6;             

div_norm  = div_rec  / max(abs(div_rec));
curl_norm = curl_rec / max(abs(curl_rec));

envDiv  = abs(hilbert(div_norm));
envCurl = abs(hilbert(curl_norm));

envDiv  = envDiv  / (max(envDiv));
envCurl = envCurl / (max(envCurl));

[pkDiv,  tDiv_us]  = findpeaks(envDiv,  t_us,'MinPeakHeight', threshDiv,  'MinPeakDistance', 0.3);

[pkCurl, tCurl_us] = findpeaks(envCurl, t_us,'MinPeakHeight', threshCurl, 'MinPeakDistance', 0.3);

fprintf('Detected div(u) peaks (P proxy): [t_us  env]\n');
disp([tDiv_us(:)  pkDiv(:)]);
fprintf('Detected curl(u) peaks (S proxy): [t_us  env]\n');
disp([tCurl_us(:) pkCurl(:)]);

cand_times_us = unique([tDiv_us(:); tCurl_us(:)]);
nC = numel(cand_times_us);

it_cand    = zeros(nC,1);
Pfrac      = zeros(nC,1);
Sfrac      = zeros(nC,1);
labels_num = strings(nC,1);

for k = 1:nC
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
T = table(cand_times_us, Pfrac, Sfrac, labels_num,'VariableNames',{'t_us','Pfrac','Sfrac','Class'});
disp(T);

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

if doSnapshots
    fprintf('\nShowing snapshots at candidate times (µs):\n');
    disp(cand_times_us.');

    for k = 1:nC
        it    = it_cand(k);
        t_here = t_us(it);
        cls    = labels_num(k);

        Div_here  = Div(:,:,it);
        Curl_here = Curl(:,:,it);

        figure('Color','w','Name',sprintf('Snapshots at t = %.2f µs', t_here));

        subplot(2,1,1);
        imagesc(x_axis_mm, y_axis_mm, Div_here);
        axis image; set(gca,'YDir','normal');
        colormap(turbo); colorbar;
        xlabel('x (mm)'); ylabel('y (mm)');
        title(sprintf('div(u) at t = %.2f \\mus [P proxy]', t_here));
        hold on;
    
        y_bottom = y_top_mm + plateHeight_mm;
        plot([xs_mm xs_mm],[y_top_mm y_bottom],'w--','LineWidth',1.0);
        plot([xr_mm xr_mm],[y_top_mm y_bottom],'w--','LineWidth',1.0);
    
        plot(xs_mm, 29.4, 'ws','MarkerFaceColor','w','MarkerSize',6);
        plot(xr_mm, 29.4, 'ks','MarkerFaceColor','k','MarkerSize',6);
        hold off;
    
        subplot(2,1,2);
        imagesc(x_axis_mm, y_axis_mm, Curl_here);
        axis image; set(gca,'YDir','normal');
        colormap(turbo); colorbar;
        xlabel('x (mm)'); ylabel('y (mm)');
        title(sprintf('curl(u) at t = %.2f \\mus [S proxy]', t_here));
        hold on;
    
        plot([xs_mm xs_mm],[y_top_mm y_bottom],'w--','LineWidth',1.0);
        plot([xr_mm xr_mm],[y_top_mm y_bottom],'w--','LineWidth',1.0);

        plot(xs_mm, 29.4, 'ws','MarkerFaceColor','w','MarkerSize',6);
        plot(xr_mm, 29.4, 'ks','MarkerFaceColor','k','MarkerSize',6);
        hold off;

        sgtitle(sprintf('t = %.2f \\mus, Class = %s', t_here, cls));

    end
end

fprintf('\nFinished Helmholtz div/curl receiver analysis.\n');


function [U, dx, dy, dt] = load_stack(fname)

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

data = reshape(single(data), [Nx,Ny,Nt]);
U    = permute(data, [2,1,3]);          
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
