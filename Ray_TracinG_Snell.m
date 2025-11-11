%% Snell-style ray tracing for complex EDF plate geometry
%   - Source & receiver on top surface
%   - Flat oblique crack inside plate
%   - Multiple circular defects (centre-bounce approximation)
%   - Flat backwall at y = y_bot
%   - Computes PP/PS/SP/SS paths via each circle
%   - Computes PP/PS/SP/SS via crack (specular point)
%   - Computes PP/SS via backwall (specular point on y = y_bot)
%   - Uses specular reflection (Snell) for crack + backwall geometry

% clear; clc; close all;

%% 1. Geometry (mm)

x_min = -50;  x_max = 50;
y_top =   0;  y_bot = 35;

% Source & receiver (top surface)
S = [-21.3; 0.0];   % source
R = [ 21.3; 0.0];   % receiver

% Crack endpoints (oblique segment)
A = [-48.0;  1.5];
B = [ -8.2; 33.5];

% Circular defects (centres + radii)
C_centres = [ -40.0   0.0   25.0   16.0    0.0;   % x-coords
                5.0  23.0   17.0   27.0    5.0];  % y-coords
R_circles = [  2.0    1.0    1.5    0.7    0.5];  % radii (mm)
nC = numel(R_circles);

% Wave speeds (m/s)
cP = 5900;   % longitudinal
cS = 3230;   % shear

mm2m = 1e-3;

%% 2. Specular points for crack and backwall

% Crack (oblique segment)
[Pcrack, okCrack] = specular_on_segment(S, R, A, B);
if ~okCrack
    warning('Specular point lies outside crack segment – geometry check needed.');
end

% Backwall (horizontal line y = y_bot)
[Pbw, okBw] = specular_on_horizontal(S, R, y_bot);
if ~okBw
    warning('Backwall specular point computation failed – check geometry.');
end

%% 3. Basic distances

% Direct top-surface distance (for reference)
Ldir = norm((R - S) * mm2m);   % m

% Crack: use Snell/specular point
L_S_Pc = norm((Pcrack - S) * mm2m);   % S -> Pcrack
L_Pc_R = norm((R      - Pcrack) * mm2m); % Pcrack -> R
LtotK  = L_S_Pc + L_Pc_R;

% Backwall: specular point on y = y_bot
L_S_Pbw = norm((Pbw - S) * mm2m);
L_Pbw_R = norm((R   - Pbw) * mm2m);
LtotBW  = L_S_Pbw + L_Pbw_R;

%% 4. Build ray table: geometry + travel times

% Helper for P/S "energy-like" fractions based on path length
energyFrac = @(Lp, Ls) deal( ...
    (Lp^2)/(Lp^2 + Ls^2 + eps), ...
    (Ls^2)/(Lp^2 + Ls^2 + eps) );

paths = {};

% --- 4.1 Direct P & S (reference) ---

% Direct P
Lp = Ldir; Ls = 0;
tPdir = Lp / cP;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Direct P",'Lp',Lp,'Ls',Ls,...
    't',tPdir,'Pfrac',Pf,'Sfrac',Sf);

% Direct S
Lp = 0; Ls = Ldir;
tSdir = Ls / cS;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Direct S",'Lp',Lp,'Ls',Ls,...
    't',tSdir,'Pfrac',Pf,'Sfrac',Sf);

% --- 4.2 Circle paths (centre bounce for EACH circle) ---

for j = 1:nC
    Cj = C_centres(:,j);
    Rc = R_circles(j);

    L_S_C = norm((Cj - S) * mm2m);
    L_C_R = norm((R  - Cj) * mm2m);
    LtotC = L_S_C + L_C_R;

    % PP
    Lp = LtotC; Ls = 0;
    t = Lp / cP;
    [Pf,Sf] = energyFrac(Lp,Ls);
    paths{end+1} = struct('name',sprintf("Circle%d PP",j),...
        'Lp',Lp,'Ls',Ls,'t',t,'Pfrac',Pf,'Sfrac',Sf);

    % PS
    Lp = L_S_C; Ls = L_C_R;
    t = Lp/cP + Ls/cS;
    [Pf,Sf] = energyFrac(Lp,Ls);
    paths{end+1} = struct('name',sprintf("Circle%d PS",j),...
        'Lp',Lp,'Ls',Ls,'t',t,'Pfrac',Pf,'Sfrac',Sf);

    % SP
    Lp = L_C_R; Ls = L_S_C;
    t = Lp/cP + Ls/cS;
    [Pf,Sf] = energyFrac(Lp,Ls);
    paths{end+1} = struct('name',sprintf("Circle%d SP",j),...
        'Lp',Lp,'Ls',Ls,'t',t,'Pfrac',Pf,'Sfrac',Sf);

    % SS
    Lp = 0; Ls = LtotC;
    t = Ls / cS;
    [Pf,Sf] = energyFrac(Lp,Ls);
    paths{end+1} = struct('name',sprintf("Circle%d SS",j),...
        'Lp',Lp,'Ls',Ls,'t',t,'Pfrac',Pf,'Sfrac',Sf);
end

% --- 4.3 Crack paths (Snell/specular geometry) ---

% PP
Lp = LtotK; Ls = 0;
t = Lp / cP;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Crack PP",'Lp',Lp,'Ls',Ls,'t',t,...
    'Pfrac',Pf,'Sfrac',Sf);

% PS
Lp = L_S_Pc; Ls = L_Pc_R;
t = Lp/cP + Ls/cS;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Crack PS",'Lp',Lp,'Ls',Ls,'t',t,...
    'Pfrac',Pf,'Sfrac',Sf);

% SP
Lp = L_Pc_R; Ls = L_S_Pc;
t = Lp/cP + Ls/cS;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Crack SP",'Lp',Lp,'Ls',Ls,'t',t,...
    'Pfrac',Pf,'Sfrac',Sf);

% SS
Lp = 0; Ls = LtotK;
t = Ls / cS;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Crack SS",'Lp',Lp,'Ls',Ls,'t',t,...
    'Pfrac',Pf,'Sfrac',Sf);

% --- 4.4 Backwall PP & SS (specular on y = y_bot) ---

% Backwall PP
Lp = LtotBW; Ls = 0;
t = Lp / cP;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Backwall PP",'Lp',Lp,'Ls',Ls,'t',t,...
    'Pfrac',Pf,'Sfrac',Sf);

% Backwall SS
Lp = 0; Ls = LtotBW;
t = Ls / cS;
[Pf,Sf] = energyFrac(Lp,Ls);
paths{end+1} = struct('name',"Backwall SS",'Lp',Lp,'Ls',Ls,'t',t,...
    'Pfrac',Pf,'Sfrac',Sf);

%% 5. Put everything into a table

n = numel(paths);
ID      = (1:n).';
name    = strings(n,1);
L_P_m   = zeros(n,1);
L_S_m   = zeros(n,1);
t_us    = zeros(n,1);
Pfrac   = zeros(n,1);
Sfrac   = zeros(n,1);

for i = 1:n
    name(i)  = paths{i}.name;
    L_P_m(i) = paths{i}.Lp;
    L_S_m(i) = paths{i}.Ls;
    t_us(i)  = paths{i}.t * 1e6;
    Pfrac(i) = paths{i}.Pfrac;
    Sfrac(i) = paths{i}.Sfrac;
end

T = table(ID, name, L_P_m, L_S_m, t_us, Pfrac, Sfrac);
disp('Ray paths and theoretical travel times (Snell/specular crack + backwall + circles):');
disp(T);

%% 6. Geometry + example rays plot

figure('Color','w'); hold on; axis equal;

% Plate outline
plot([x_min x_max x_max x_min x_min], ...
     [y_top y_top y_bot y_bot y_top], 'k-','LineWidth',1.5);

% Source, receiver
plot(S(1),S(2),'rs','MarkerFaceColor','r','MarkerSize',8);
text(S(1),S(2)-1,'Source','Color','r','HorizontalAlignment','center');

plot(R(1),R(2),'bs','MarkerFaceColor','b','MarkerSize',8);
text(R(1),R(2)-1,'Receiver','Color','b','HorizontalAlignment','center');

% Crack
plot([A(1) B(1)],[A(2) B(2)],'r-','LineWidth',2);
plot(A(1),A(2),'ro','MarkerFaceColor','r');
plot(B(1),B(2),'ro','MarkerFaceColor','r');
text(A(1)-4,A(2)+1,'Crack','Color','r');

% Circles
th = linspace(0,2*pi,200);
for j = 1:nC
    Cj = C_centres(:,j);
    Rc = R_circles(j);
    plot(Cj(1)+Rc*cos(th), Cj(2)+Rc*sin(th),'m-','LineWidth',1.5);
    plot(Cj(1),Cj(2),'mo','MarkerFaceColor','m');
    text(Cj(1)+Rc+1, Cj(2), sprintf('C%d',j),'Color','m');
end

% Direct path
plot([S(1) R(1)],[S(2) R(2)],'k-','LineWidth',1.0);
text(0, y_top-1, 'Direct', 'HorizontalAlignment','center');

% Example circle PP path (use circle #2 as representative)
if nC >= 2
    Cex = C_centres(:,2);  % central circle (0,23) in your geometry
    plot([S(1) Cex(1) R(1)],[S(2) Cex(2) R(2)],'g-','LineWidth',1.2);
    text(Cex(1),Cex(2)-1.5,'via circle (ex.)','Color','g', ...
         'HorizontalAlignment','center');
end

% Crack PP path with specular point
if okCrack
    plot([S(1) Pcrack(1) R(1)], [S(2) Pcrack(2) R(2)],...
        'c-','LineWidth',1.2);
    text(Pcrack(1),Pcrack(2)-1,'via crack','Color',[0 0.6 0.8],...
         'HorizontalAlignment','center');
end

% Backwall PP path with specular point
if okBw
    plot([S(1) Pbw(1) R(1)],[S(2) Pbw(2) R(2)],'y-','LineWidth',1.2);
    plot(Pbw(1),Pbw(2),'yo','MarkerFaceColor','y');
    text(Pbw(1)+1,Pbw(2),'Backwall','Color','y',...
         'HorizontalAlignment','left');
end

xlabel('x (mm)');
ylabel('y (mm)');
title('Snell/specular rays in complex EDF plate');
set(gca,'YDir','reverse'); grid on;
hold off;

%% --- Helper functions -------------------------------------------------

function [P, ok] = specular_on_segment(S, R, A, B)
% Compute specular reflection point P on segment AB such that
% path S->P->R corresponds to reflection of R across the line AB.

    d = B - A;
    d_norm = norm(d);
    if d_norm < eps
        P = A; ok = false; return;
    end
    d_hat = d / d_norm;

    % Out-of-plane normal (in 2D) for the line
    n = [-d_hat(2); d_hat(1)];

    % Mirror R across line through A with normal n
    v     = R - A;
    distN = dot(v,n);
    Rmir  = R - 2*distN*n;

    % Intersection of line S -> Rmir with line A -> B
    v1 = Rmir - S;  
    M  = [v1, -d];  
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
% Specular reflection point on horizontal line y = y_line.

    Ry = R(2);
    % Mirror R across horizontal line y = y_line
    Rmir = [R(1); 2*y_line - Ry];

    v = Rmir - S;

    if abs(v(2)) < 1e-12
        P = [NaN; NaN]; ok = false; return;
    end

    lambda = (y_line - S(2)) / v(2);
    P = S + lambda * v;

    ok = (lambda >= 0) && (lambda <= 1);
end
