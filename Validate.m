% %% Validate
% [ux, Nx, Ny, Nt, dx, dy, dt] = load_ins('ins2000-000.dat');   % u_x
% [uy, ~,  ~,  ~,  ~,  ~,  ~]  = load_ins('ins3000-000.dat');   % u_y
% [div_v,  ~, ~, ~, ~, ~, ~]   = load_ins('ins4000-000.dat');   % DIV (P)
% [curl_v, ~, ~, ~, ~, ~, ~]   = load_ins('ins5000-000.dat');   % CURL (S)

fprintf('Sizes: ux=%dx%dx%d | uy=%dx%dx%d\n', size(ux), size(uy));
fprintf('div=%dx%dx%d | curl=%dx%dx%d\n', size(div_v), size(curl_v));

k = round(Nt/2);

[div_m, curl_m] = compute_div_curl(ux(:,:,k), uy(:,:,k), dx, dy);

divV_slice  = double(div_v(:,:,k));
curlV_slice = double(curl_v(:,:,k));

[nyv, nxv] = size(divV_slice);
div_m  = div_m(1:nyv, 1:nxv);
curl_m = curl_m(1:nyv, 1:nxv);

d_r = corr( div_m(:),  divV_slice(:),  'rows','complete' );
c_r = corr( curl_m(:), curlV_slice(:), 'rows','complete' );

fprintf('corr(our DIV, act DIV)   = %.2f\n', d_r);
fprintf('corr(our CURL, act CURL) = %.2f\n', c_r);
if d_r < 0 
    disp('Note: DIV sign differs (convention)'); 
elseif c_r < 0
    disp('Note: CURL sign differs (convention)'); 
end

figure('Name','DIV compare','Color','w');
ax1=subplot(2,2,1); imagesc(div_m);       axis image; colorbar; title('our div');
ax2=subplot(2,2,2); imagesc(divV_slice);  axis image; colorbar; title('act div');
cl_div = prctile(abs([div_m(:); divV_slice(:)]), 99);
set([ax1 ax2],'CLim',[-cl_div cl_div]);
subplot(2,2,3); imagesc(divV_slice - div_m); axis image; colorbar; title('difference (act - our)');

figure('Name','CURL compare','Color','w');
ax3=subplot(2,2,1); imagesc(curl_m);      axis image; colorbar; title('our curl');
ax4=subplot(2,2,2); imagesc(curlV_slice); axis image; colorbar; title('act curl');
cl_cur = prctile(abs([curl_m(:); curlV_slice(:)]), 99);
set([ax3 ax4],'CLim',[-cl_cur cl_cur]);
subplot(2,2,3); imagesc(curlV_slice - curl_m); axis image; colorbar; title('difference (act - our)');
