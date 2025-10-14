%% Receiver traces & P/S labelling from our Helmholtz fields

uxFile   = 'ins2000-000.dat';   % u_x
uyFile   = 'ins3000-000.dat';   % u_y
divVFile = 'ins4000-000.dat';   % divergence
curlVFile= 'ins5000-000.dat';   % curl
ascFile  = 'ascan000-000-000.dat'; % Ascan

% Load displacement & A-scan
[ux, Nx, Ny, Nt, dx, dy, dt] = load_ins(uxFile);
[uy, ~,  ~,  ~,  ~,  ~,  ~]  = load_ins(uyFile);
[ascan, tA, rx_x, rx_y, dtA] = load_ascan(ascFile);

% Mic pixel from header
ix = min(max(1, round(rx_x)), Nx);
iy = min(max(1, round(rx_y)), Ny);

div_rec  = zeros(Nt,1);
curl_rec = zeros(Nt,1);

for t = 1:Nt
    [div2, curl2] = compute_div_curl(ux(:,:,t), uy(:,:,t), dx, dy); % (Ny-2)x(Nx-2)

    iy0 = min(max(iy-1,1), size(div2,1));
    ix0 = min(max(ix-1,1), size(div2,2));
    div_rec(t)  = div2(iy0, ix0);
    curl_rec(t) = curl2(iy0, ix0);
end

t_sim = (0:Nt-1)' * dt;

figure; plot(t_sim,div_rec,'r',t_sim,curl_rec,'b'); 
grid on;
legend('div (P)','curl (S)'); title('Receiver traces from our Helmholtz fields');

% Envelopes + per-channel scaling
envP = abs(hilbert(div_rec)); 
envS = abs(hilbert(curl_rec));
envP = movmean(envP, 11);     
envS = movmean(envS, 11);
sP = prctile(envP,99); 

if sP==0
    sP=max(envP)+eps; 
end
sS = prctile(envS,99); 
if sS==0
    sS=max(envS)+eps; 
end

envPn = envP/sP; 
envSn = envS/sS;

activity = envPn + envSn;
thr     = 0.20*max(activity);        
ignore  = round(0.02*numel(activity));
actMask = activity; actMask(1:ignore)=0; actMask = actMask > thr;

d = diff([false; actMask; false]);
starts = find(d==1);
stops  = find(d==-1)-1;

minLen = round(0.5e-6/dt);
keep = (stops - starts + 1) >= minLen;
starts = starts(keep); stops = stops(keep);

labels = strings(numel(starts),1);
PFrac  = zeros(numel(starts),1);
SFrac  = zeros(numel(starts),1);
conf   = zeros(numel(starts),1);
segT   = zeros(numel(starts),2);

for k = 1:numel(starts)
    idx = starts(k):stops(k);
    EP = sum(envPn(idx).^2); ES = sum(envSn(idx).^2);
    PFrac(k) = EP/(EP+ES+eps); SFrac(k) = ES/(EP+ES+eps);
    if PFrac(k) > 0.65 
        labels(k) = "P";   
        conf(k)=PFrac(k);
    elseif SFrac(k) > 0.65
        labels(k) = "S";    
        conf(k)=SFrac(k);
    else                  
        labels(k) = "Both"; conf(k)=max(PFrac(k),SFrac(k));
    end 
    segT(k,:) = [t_sim(starts(k)) t_sim(stops(k))];
end

%% Plot A-scan with coloured P/S/Both bands
figure('Color','w');
plot(tA, ascan, 'k'); grid on; hold on
yl = ylim;

for k = 1:numel(starts)
    col = [1 0 0];                       
    if labels(k)=="S"
        col=[0 0 1]; 
    end
    if labels(k)=="Both"
        col=[0.6 0 0.8]; 
    end
    patch([segT(k,1) segT(k,2) segT(k,2) segT(k,1)],[yl(1) yl(1) yl(2) yl(2)], col,'FaceAlpha',0.14, 'EdgeColor','none');
end

plot(tA, ascan, 'k');                    
xlabel('Time (s)'); ylabel('A-scan amplitude');
title('A-scan with P/S/Both segments (from Helmholtz of u_x,u_y)');
legend('A-scan','Location','northeast');

T = table( (1:numel(starts))', segT(:,1)*1e6, segT(:,2)*1e6, labels, round(PFrac,3), round(SFrac,3), round(conf,3),'VariableNames',{'Seg','t_start_us','t_end_us','Label','Pfrac','Sfrac','Confidence'});
disp(T);
