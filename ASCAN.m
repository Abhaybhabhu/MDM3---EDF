[asc, tA, rx_x, rx_y, dtA, NtA] = load_ascan('ascan000-000-000.dat');

ix = max(1, round(rx_x)); 
iy = max(1, round(rx_y));

% Plot
figure; plot(tA, asc, 'k'); grid on
xlabel('Time (s)'); ylabel('A-scan amplitude'); title('Receiver A-scan');
