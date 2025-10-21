
"""
Full RTM PP/SS imaging + animations + forward/backward visualization
P forward (ins4000)  S forward (ins5000)
A-scan filtered + auto window
Backprop for vp/vs
RTM imaging (PP, SS, PP^2-SS^2)
Side-by-side animations (forward/backward for P,S)
Snapshots + PNG outputs
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import os


def load_ins_text(path):
    with open(path, 'r') as f:
        Nx, Ny, Nt = map(int, f.readline().split())
        dx, dy, dt = map(float, f.readline().split())
        vals = np.loadtxt(f)
    assert vals.size == Nx*Ny*Nt, f"Size mismatch {vals.size} vs {Nx*Ny*Nt}"
    data = vals.reshape((Nt, Ny, Nx))
    print(f"[LOAD] {path}: Nx={Nx}, Ny={Ny}, Nt={Nt}, dt={dt:.2e} s")
    return np.transpose(data, (1,2,0)).astype(np.float32), Nx, Ny, Nt, dx, dy, dt


def load_ascan_text(path):
    with open(path, 'r') as f:
        lines = [l.strip() for l in f if l.strip()]

    if lines[0].startswith('#'):
        parts = lines[1].split()
        Nt = int(parts[0]); dt = float(parts[1])
        rx_x = float(parts[2]); rx_y = float(parts[3])
        start = 2
    else:
        p = lines[0].split()
        Nt = int(p[0]); dt = float(p[1])
        rx_x = rx_y = 0.0; start = 1

    vals = []
    for ln in lines[start:]:
        try: vals.append(float(ln.split()[0]))
        except: pass
    trace = np.array(vals, dtype=np.float64)[:Nt]
    trace -= trace.mean()
    trace /= (np.max(np.abs(trace))+1e-12)
    print(f"[ASCAN] Nt={trace.size}, dt={dt:.3e} s, rx=({rx_x:.1f},{rx_y:.1f})")
    return trace, dt, rx_x, rx_y



def fft_bandpass(x, dt, fmin=None, fmax=None):
    n = len(x)
    X = np.fft.rfft(x)
    freqs = np.fft.rfftfreq(n, d=dt)
    mask = np.ones_like(X)
    if fmin is not None: mask[freqs < fmin] = 0.0
    if fmax is not None: mask[freqs > fmax] = 0.0
    return np.fft.irfft(X * mask, n=n)


def hilbert_envelope(x):
    n = len(x)
    X = np.fft.fft(x)
    H = np.zeros(n)
    if n%2==0:
        H[0]=1; H[n//2]=1; H[1:n//2]=2
    else:
        H[0]=1; H[1:(n+1)//2]=2
    return np.abs(np.fft.ifft(X*H)).real


def auto_pick_window(x, pad_left=40, pad_right=100, frac=0.1):
    env = hilbert_envelope(x)
    thr = frac*(env.max()+1e-12)
    idx = np.where(env>thr)[0]
    if len(idx)==0: return 0, len(x)
    i0 = max(0, idx[0]-pad_left)
    i1 = min(len(x), idx[-1]+pad_right)
    return i0, i1



def make_damping(Ny, Nx, n_pad=30, start=0.1):
    m = np.ones((Ny, Nx), dtype=np.float32)
    tx = np.linspace(start, 1.0, n_pad).astype(np.float32)
    ty = np.linspace(start, 1.0, n_pad).astype(np.float32)
    m[:n_pad,:]*=ty[:,None]; m[-n_pad:,:]*=ty[::-1,None]
    m[:,:n_pad]*=tx[None,:]; m[:,-n_pad:]*=tx[::-1][None,:]
    return m


def backprop_ascan(ascan, v, dx, dy, dt, Nx, Ny, rx_ix, rx_iy,
                   gain=45.0, cfl_max=0.5, value_clip=200.0):
    Nt = ascan.size
    B = np.zeros((Ny, Nx, Nt), dtype=np.float32)
    P = np.zeros((Ny, Nx), dtype=np.float32)
    Pm1 = np.zeros_like(P)
    asc_rev = (ascan[::-1]*gain).astype(np.float32)

    C = v*dt/min(dx,dy)
    substeps = int(np.ceil(max(C/cfl_max,1)))
    dt_sub = dt/substeps
    c2dt2 = (v*dt_sub)**2
    damp = make_damping(Ny, Nx, n_pad=30, start=0.1)

    print(f"[BWD] v={v:.1f} | Courant={C:.3f} -> substeps={substeps}")

    for it in range(Nt):
        for _ in range(substeps):
            d2x = (np.roll(P,-1,1)-2*P+np.roll(P,1,1))/(dx**2)
            d2y = (np.roll(P,-1,0)-2*P+np.roll(P,1,0))/(dy**2)
            Pp1 = 2*P - Pm1 + c2dt2*(d2x+d2y)
            if 0<=rx_iy<Ny and 0<=rx_ix<Nx:
                Pp1[rx_iy,rx_ix]+=asc_rev[it]
            Pp1*=damp
            np.clip(Pp1,-value_clip,value_clip,out=Pp1)
            Pm1,P = P,Pp1
        B[:,:,it]=P
    print(f"[BWD] Done | Max amp={np.nanmax(np.abs(B)):.2e}")
    return B



def zero_lag_image(F,B):
    Nt = min(F.shape[2],B.shape[2])
    return np.sum(F[:,:,:Nt]*B[:,:,:Nt],axis=2)


def log_norm(img):
    a = np.abs(img)
    a /= (a.max()+1e-20)
    return np.log10(a+1e-6)



def make_animation(F,B,dt,sx,sy,out_gif,titleL="Forward",titleR="Backward"):
    Ny,Nx,Nt = F.shape[0],F.shape[1],min(F.shape[2],B.shape[2])
    F=F[:,:,:Nt]; B=B[:,:,:Nt]
    Fmax=np.max(np.abs(F))+1e-12
    fig,(ax1,ax2)=plt.subplots(1,2,figsize=(10,4))
    im1=ax1.imshow(F[:,:,0]/Fmax,cmap='seismic',vmin=-0.05,vmax=0.05)
    im2=ax2.imshow(B[:,:,0],cmap='seismic',vmin=-0.05,vmax=0.05)
    ax1.plot(sx,sy,'ro'); ax2.plot(sx,sy,'ro')
    ax1.set_title(titleL); ax2.set_title(titleR)
    time_text=ax2.text(10,10,'',color='white')

    def update(it):
        im1.set_data(F[:,:,it]/Fmax)
        rms=np.sqrt(np.mean(B[:,:,it]**2))+1e-12
        im2.set_data(B[:,:,it]/(3*rms))
        time_text.set_text(f"t={it*dt*1e6:.2f} µs")
        return im1,im2,time_text

    ani=animation.FuncAnimation(fig,update,frames=range(0,Nt,2),interval=40,blit=False)
    ani.save(out_gif,writer='pillow',fps=15)
    plt.close(fig)
    print(f" Saved: {out_gif}")


# ------------------- MAIN -------------------
if __name__=="__main__":
    os.makedirs("output",exist_ok=True)

    # 1) Load forward fields
    Fp,Nx,Ny,Nt,dx,dy,dt = load_ins_text("ins4000-000.dat")
    try:
        Fs,*_ = load_ins_text("ins5000-000.dat")
    except:
        Fs=None
        print(" 未找到 ins5000，跳过SS。")

    # 2) Load & preprocess A-scan
    asc,dtA,rx_x,rx_y = load_ascan_text("ascan000-000-000.dat")
    fmin,fmax = 0.8e6,4.0e6
    asc_bp = fft_bandpass(asc,dt,fmin=fmin,fmax=fmax)
    i0,i1 = auto_pick_window(asc_bp,40,100,frac=0.1)
    asc_win = asc_bp[i0:i1]
    print(f"[ASCAN] Band {fmin/1e6:.1f}-{fmax/1e6:.1f} MHz | Window={i0}:{i1} Nt={len(asc_win)}")

    # 3) Backprop (P,S)
    rx_ix=int(np.clip(rx_x,0,Nx-1)); rx_iy=int(np.clip(rx_y,0,Ny-1))
    vp,vs=5900.0,3230.0
    Bp=backprop_ascan(asc_win,vp,dx,dy,dt,Nx,Ny,rx_ix,rx_iy)
    Bs=backprop_ascan(asc_win,vs,dx,dy,dt,Nx,Ny,rx_ix,rx_iy) if Fs is not None else None

    # 4) Align lengths
    NtP=min(Fp.shape[2],Bp.shape[2]); Fp=Fp[:,:,:NtP]; Bp=Bp[:,:,:NtP]
    if Fs is not None:
        NtS=min(Fs.shape[2],Bs.shape[2]); Fs=Fs[:,:,:NtS]; Bs=Bs[:,:,:NtS]

    # 5) Imaging
    Im_PP=zero_lag_image(Fp,Bp)
    Im_SS=zero_lag_image(Fs,Bs) if Fs is not None else np.zeros_like(Im_PP)
    PPn=Im_PP/(np.max(np.abs(Im_PP))+1e-20)
    SSn=Im_SS/(np.max(np.abs(Im_SS))+1e-20)
    Contrast=PPn**2-SSn**2

    # 6) Save imaging figure
    plt.figure(figsize=(16,5))
    plt.subplot(1,3,1); plt.imshow(log_norm(Im_PP),cmap='gray',aspect='auto'); plt.title("PP imaging")
    plt.subplot(1,3,2); plt.imshow(log_norm(Im_SS),cmap='gray',aspect='auto'); plt.title("SS imaging")
    plt.subplot(1,3,3)
    vmax=np.max(np.abs(Contrast))
    plt.imshow(Contrast,cmap='seismic',aspect='auto',vmin=-vmax,vmax=vmax)
    plt.title("PP² - SS² contrast")
    plt.tight_layout()
    plt.savefig("output/rtm_pp_ss_contrast.png",dpi=300)
    plt.show()
    print(" Saved: output/rtm_pp_ss_contrast.png")

    # 7) Snapshot example (mid time)
    plt.figure(figsize=(12,5))
    mid=NtP//2
    plt.subplot(1,2,1)
    plt.imshow(Fp[:,:,mid]/(np.max(np.abs(Fp))+1e-12),cmap='seismic',aspect='auto',vmin=-0.05,vmax=0.05)
    plt.plot(rx_ix,rx_iy,'ro'); plt.title("Forward P snapshot")
    plt.subplot(1,2,2)
    plt.imshow(Bp[:,:,mid]/(np.max(np.abs(Bp))+1e-12),cmap='seismic',aspect='auto',vmin=-0.05,vmax=0.05)
    plt.plot(rx_ix,rx_iy,'ro'); plt.title("Backward P snapshot")
    plt.tight_layout(); plt.savefig("output/forwardP_backwardP_snapshot.png",dpi=300)
    plt.close()

    if Fs is not None:
        midS=NtS//2
        plt.figure(figsize=(12,5))
        plt.subplot(1,2,1)
        plt.imshow(Fs[:,:,midS]/(np.max(np.abs(Fs))+1e-12),cmap='seismic',aspect='auto',vmin=-0.05,vmax=0.05)
        plt.plot(rx_ix,rx_iy,'ro'); plt.title("Forward S snapshot")
        plt.subplot(1,2,2)
        plt.imshow(Bs[:,:,midS]/(np.max(np.abs(Bs))+1e-12),cmap='seismic',aspect='auto',vmin=-0.05,vmax=0.05)
        plt.plot(rx_ix,rx_iy,'ro'); plt.title("Backward S snapshot")
        plt.tight_layout(); plt.savefig("output/forwardS_backwardS_snapshot.png",dpi=300)
        plt.close()

    # 8) Animations
    make_animation(Fp,Bp,dt,rx_ix,rx_iy,"output/forwardP_backwardP.gif",
                   "Forward P (ins4000)","Backward P (A-scan, vp)")
    if Fs is not None:
        make_animation(Fs,Bs,dt,rx_ix,rx_iy,"output/forwardS_backwardS.gif",
                       "Forward S (ins5000)","Backward S (A-scan, vs)")
