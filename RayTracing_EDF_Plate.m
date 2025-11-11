
x_min = -40;    
x_max =  40;     
y_top =   0;    
y_bot =  29.4;  
H_mm  = y_bot - y_top;  

xs = -21.2;  
ys = 0;      
xr =  20.0;  
yr = 0; 

xc =  0.0;   
yc = 22.7;  
Rc =  1.0;               

x1c = -20.0; y1c = 22.7;
x2c =  -8.5; y2c = 27.8;

x_cr_mid = 0.5*(x1c + x2c);
y_cr_mid = 0.5*(y1c + y2c);

Vp = 5900;    
Vs = 3230;    

mm2m = 1e-3;

S   = [xs, ys] * mm2m;   
R   = [xr, yr] * mm2m;   
C   = [xc, yc] * mm2m;  
CR  = [x_cr_mid, y_cr_mid] * mm2m;  

d_SR    = norm(S - R);    
d_SCirc = norm(S - C);    
d_CircR = norm(C - R);   

d_SCr   = norm(S - CR);    
d_CrR   = norm(CR - R);   

L_bw_m = 2 * H_mm * mm2m;  

names   = {};
L_P_all = [];
L_S_all = [];

names{end+1}   = "Direct P";
L_P_all(end+1) = d_SR;
L_S_all(end+1) = 0;

names{end+1}   = "Direct S";
L_P_all(end+1) = 0;
L_S_all(end+1) = d_SR;

names{end+1}   = "Circle PP";
L_P_all(end+1) = d_SCirc + d_CircR;
L_S_all(end+1) = 0;

names{end+1}   = "Circle PS";
L_P_all(end+1) = d_SCirc;
L_S_all(end+1) = d_CircR;

names{end+1}   = "Circle SP";
L_P_all(end+1) = d_CircR;
L_S_all(end+1) = d_SCirc;

names{end+1}   = "Circle SS";
L_P_all(end+1) = 0;
L_S_all(end+1) = d_SCirc + d_CircR;

names{end+1}   = "Crack PP";
L_P_all(end+1) = d_SCr + d_CrR;
L_S_all(end+1) = 0;

names{end+1}   = "Crack PS";
L_P_all(end+1) = d_SCr;
L_S_all(end+1) = d_CrR;

names{end+1}   = "Crack SP";
L_P_all(end+1) = d_CrR;
L_S_all(end+1) = d_SCr;

names{end+1}   = "Crack SS";
L_P_all(end+1) = 0;
L_S_all(end+1) = d_SCr + d_CrR;

names{end+1}   = "Backwall PP";
L_P_all(end+1) = L_bw_m;
L_S_all(end+1) = 0;

names{end+1}   = "Backwall SS";
L_P_all(end+1) = 0;
L_S_all(end+1) = L_bw_m;

L_P_all = L_P_all(:);
L_S_all = L_S_all(:);

t_all    = L_P_all./Vp + L_S_all./Vs;   
t_all_us = t_all * 1e6;                  

t_P   = L_P_all./Vp;
t_S   = L_S_all./Vs;
Pfrac = t_P ./ (t_P + t_S + eps);
Sfrac = t_S ./ (t_P + t_S + eps);


T = table( (1:numel(names)).', names(:), ...
           L_P_all, L_S_all, ...
           t_all_us, Pfrac, Sfrac, ...
           'VariableNames', ...
           {'ID','Path','L_P_m','L_S_m','t_us','Pfrac','Sfrac'});

disp('Ray paths and theoretical travel times (straight rays, constant cP/cS):');
disp(T);


figure('Color','w','Name','EDF plate geometry with simple rays');
hold on; axis equal;

plot([x_min x_max x_max x_min x_min], ...
     [y_top y_top y_bot y_bot y_top], 'k-','LineWidth',1.5);

plot(xs, ys, 'rs','MarkerFaceColor','r','MarkerSize',8);
text(xs, ys-1, 'Source','Color','r','HorizontalAlignment','center');

plot(xr, yr, 'bs','MarkerFaceColor','b','MarkerSize',8);
text(xr, yr-1, 'Receiver','Color','b','HorizontalAlignment','center');

theta = linspace(0,2*pi,200);
plot(xc + Rc*cos(theta), yc + Rc*sin(theta), 'm-','LineWidth',1.5);
plot(xc, yc, 'mo','MarkerFaceColor','m','MarkerSize',6);
text(xc+2, yc, 'Circle','Color','m');

plot([x1c x2c],[y1c y2c],'r-','LineWidth',2);
plot(x1c,y1c,'ro','MarkerFaceColor','r','MarkerSize',5);
plot(x2c,y2c,'ro','MarkerFaceColor','r','MarkerSize',5);
text(x1c-4, y1c+1, 'Crack','Color','r');

plot([xs xr],[ys yr],'k--','LineWidth',1.0);
text(0.5*(xs+xr), ys-1.5, 'Direct','HorizontalAlignment','center');

plot([xs xc xr],[ys yc yr],'g-','LineWidth',1.0);
text(xc, yc-2, 'via circle','Color','g','HorizontalAlignment','center');

plot([xs x_cr_mid xr],[ys y_cr_mid yr],'c-','LineWidth',1.0);
text(x_cr_mid, y_cr_mid-2, 'via crack','Color','c','HorizontalAlignment','center');

plot([xs xs],[y_top y_bot],'k:','LineWidth',1.2);
text(xs-3, 0.5*(y_top+y_bot), 'Backwall','Rotation',90,...
     'HorizontalAlignment','center','Color','k');

xlabel('x (mm)');
ylabel('y (mm)');
title('EDF plate geometry with simple straight rays');
set(gca,'YDir','reverse'); 
grid on;
hold off;
