divFile  = 'ins4000-000.dat';   % divergence -> P
curlFile = 'ins5000-000.dat';   % curl -> S
ascFile  = 'ascan000-000-000.dat';

[~, Nx, Ny, Nt, dx, dy, dt] = load_ins(divFile);
fprintf('INS header: Nx=%d Ny=%d Nt=%d | dx=%.3e m dy=%.3e m dt=%.3e s\n', Nx,Ny,Nt,dx,dy,dt);

[asc, tA, rx_x, rx_y, dtA, NtA] = load_ascan(ascFile);
fprintf('ASCAN: Nt=%d dt=%.3e s | rx=(%.3f, %.3f)\n', NtA, dtA, rx_x, rx_y);

[div,~,~,~,~,~,~]  = load_ins(divFile);
[curl,~,~,~,~,~,~] = load_ins(curlFile);
mid = round(Nt/2);

figure('Name','Snapshot check'); 
subplot(1,2,1); imagesc(div(:,:,mid)); axis image; colorbar; title('Divergence (P) mid-slice'); xlabel x; ylabel y;
subplot(1,2,2); imagesc(curl(:,:,mid)); axis image; colorbar; title('Curl (S) mid-slice'); xlabel x; ylabel y;

figure('Name','A-scan'); plot(tA, asc, 'k'); grid on; xlabel('Time (s)'); ylabel('Amplitude'); title('Receiver A-scan');
