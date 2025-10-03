[div, Nx, Ny, Nt, dx, dy, dt] = load_ins('ins4000-000.dat'); % divergence -> P
[curl,~,~,~,~,~,~]            = load_ins('ins5000-000.dat'); % curl -> S

% Clamp indices to grid just in case
ix = min(max(1, round(rx_x)), Nx);
iy = min(max(1, round(rx_y)), Ny);

div_rec  = squeeze(div(iy, ix, :));
curl_rec = squeeze(curl(iy, ix, :));

% Envelopes for robust first-arrival picking
envP = abs(hilbert(div_rec));
envS = abs(hilbert(curl_rec));

ignore = round(0.02*Nt);       
thrP   = 0.10*max(envP);
thrS   = 0.10*max(envS);

idxP = find(envP(ignore+1:end) > thrP, 1, 'first') + ignore;
idxS = find(envS(ignore+1:end) > thrS, 1, 'first') + ignore;

tP = (idxP-1) * dt;
tS = (idxS-1) * dt;

fprintf('Receiver-based picks: P=%.3e s, S=%.3e s\n', tP, tS);

% Overlay on A-scan
figure; plot(tA, asc, 'k'); hold on; grid on
xline(tP,'r--','P pick','LabelHorizontalAlignment','left');
xline(tS,'b--','S pick','LabelHorizontalAlignment','left');
legend('A-scan','P','S'); title('A-scan with receiver-based P/S markers');
