% uxFile = 'ins2000-000.dat';   % u_x
% uyFile = 'ins3000-000.dat';   % u_y
% 
% [ux, dx, dy, dt]  = load_stack(uxFile); 
% [uy, dx2,dy2,dt2] = load_stack(uyFile);

x_min = -40;   x_max = 40;      % horizontal boundaries
y_top = 0;     y_bot = 29.4;    % top and bottom of plate

xs = -21.2;  ys = 0;           % source
xr =  20.0;  yr = 0;           % microphone / receiver

xc  = 0.0;   yc  = 22.7;       % centre
Rc  = 1.0;                    % radius (2 mm diameter)

x1c = -20.0; y1c = 22.7;
x2c =  -8.5; y2c = 27.8;

figure('Color','w');
hold on; axis equal;

plot([x_min x_max x_max x_min x_min], [y_top y_top y_bot y_bot y_top], 'k-','LineWidth',1.5);

% Source and receiver
plot(xs, ys, 'rs', 'MarkerFaceColor','r', 'MarkerSize',8);
text(xs, ys-1.0, ' Source','Color','r','HorizontalAlignment','center');

plot(xr, yr, 'bs', 'MarkerFaceColor','b', 'MarkerSize',8);
text(xr, yr-1.0, ' Receiver','Color','b','HorizontalAlignment','center');

% Circular defect
theta = linspace(0,2*pi,200);
plot(xc + Rc*cos(theta), yc + Rc*sin(theta), 'm-','LineWidth',1.5);
plot(xc, yc, 'mo','MarkerFaceColor','m','MarkerSize',6);
text(xc+1.5, yc, ' Circle defect','Color','m');

% Crack
plot([x1c x2c], [y1c y2c], 'r-','LineWidth',2);
plot(x1c, y1c, 'ro','MarkerFaceColor','r','MarkerSize',5);
plot(x2c, y2c, 'ro','MarkerFaceColor','r','MarkerSize',5);
text(x1c-2, y1c+0.5, ' Crack','Color','r');

xlabel('x (mm)');
ylabel('y (mm)');
title('EDF plate geometry: source, receiver and defects');

set(gca,'YDir','reverse'); 

grid on;
hold off;

[Ny, Nx, Nt] = size(ux);
dx_mm = dx*1e3;
dy_mm = dy*1e3;

fprintf('Loaded ux/uy: Nx=%d, Ny=%d, Nt=%d\n', Nx, Ny, Nt);
fprintf('dx = %.3f mm, dy = %.3f mm, dt = %.3f µs\n', dx_mm, dy_mm, dt*1e6);

x_mm = x_min + (0:Nx-1)*dx_mm;
y_mm = y_bot - (0:Ny-1)*dy_mm;  

fprintf('Estimated width from grid:  %.2f mm\n', (Nx-1)*dx_mm);
fprintf('Estimated height from grid: %.2f mm\n', (Ny-1)*dy_mm);

[~, ix_s] = min(abs(x_mm - xs));
[~, iy_s] = min(abs(y_mm - ys));

[~, ix_r] = min(abs(x_mm - xr));
[~, iy_r] = min(abs(y_mm - yr));

[~, ix_c]  = min(abs(x_mm - xc));
[~, iy_c]  = min(abs(y_mm - yc));

[~, ix_c1] = min(abs(x_mm - x1c));
[~, iy_c1] = min(abs(y_mm - y1c));

[~, ix_c2] = min(abs(x_mm - x2c));
[~, iy_c2] = min(abs(y_mm - y2c));

fprintf('\nGrid indices:\n');
fprintf(' Source   -> ix=%d, iy=%d\n', ix_s,  iy_s);
fprintf(' Receiver -> ix=%d, iy=%d\n', ix_r,  iy_r);
fprintf(' Circle   -> ix=%d, iy=%d\n', ix_c,  iy_c);
fprintf(' Crack P1 -> ix=%d, iy=%d\n', ix_c1, iy_c1);
fprintf(' Crack P2 -> ix=%d, iy=%d\n', ix_c2, iy_c2);

t_all_us = (0:Nt-1)*dt*1e6;
t_snapshot = 15;                   
[~, it_snap] = min(abs(t_all_us - t_snapshot));

Uy_snap = uy(:,:,it_snap);

figure('Color','w');
imagesc(x_mm, y_mm, Uy_snap);
axis image; set(gca,'YDir','reverse');
colormap(turbo); colorbar;
title(sprintf('u_y snapshot at t = %.2f µs', t_all_us(it_snap)));
xlabel('x (mm)'); ylabel('y (mm)');

hold on;
plot(xs, ys, 'ws','MarkerFaceColor','w','MarkerSize',8);
text(xs, ys-1, 'Source','Color','w','HorizontalAlignment','center');

plot(xr, yr, 'wo','MarkerFaceColor','w','MarkerSize',8);
text(xr, yr-1, 'Rec','Color','w','HorizontalAlignment','center');

% circle defect
plot(xc + Rc*cos(theta), yc + Rc*sin(theta), 'm-','LineWidth',1.5);

% crack
plot([x1c x2c], [y1c y2c], 'r-','LineWidth',2);
hold off;

function [U, dx, dy, dt] = load_stack(fname)

fid = fopen(fname,'r');
assert(fid>0, 'Cannot open %s', fname);

dims = sscanf(fgetl(fid),'%d %d %d');
Nx   = dims(1); Ny = dims(2); Nt = dims(3);

spc  = sscanf(fgetl(fid),'%f %f %f');
dx   = spc(1); dy = spc(2); dt = spc(3);

nTot = Nx*Ny*Nt;
data = fscanf(fid,'%f', nTot);
fclose(fid);

assert(numel(data)==nTot, 'File %s: expected %d values, got %d', ...
    fname, nTot, numel(data));

data = reshape(single(data), [Nx,Ny,Nt]); 
U     = permute(data, [2,1,3]);           
end

