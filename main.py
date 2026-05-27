import os            # 新增：用于删除临时文件
import tempfile      # 新增：用于生成临时文件
import math
import base64
from io import BytesIO
import numpy as np
# ... 下面的 import 保持原样 ...
import math
import base64
from io import BytesIO
import numpy as np
import matplotlib
matplotlib.use('Agg') # 强制后台绘图，防止服务器卡死
import matplotlib.pyplot as plt
import matplotlib.animation as animation  # 新增：导入动画库
from fastapi import FastAPI
from pydantic import BaseModel
from fastapi.middleware.cors import CORSMiddleware

app = FastAPI()

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

class ExperimentParams(BaseModel):
    gene_ko: str      
    temp: float       
    agar_perc: float  
    initial_od: float 
    time_h: float     

GENE_DB = {
    "WT": {"mu": 1.0, "gamma": 1.0},
    "motA": {"mu": 1.0, "gamma": 0.05},  
    "pfkA": {"mu": 0.5, "gamma": 0.9},   
    "ftsZ": {"mu": 0.2, "gamma": 0.8}    
}

def calculate_math_params(params: ExperimentParams):
    r_opt = 1.5 
    sigma = 8.0 
    r_T = r_opt * math.exp(- ((params.temp - 37.0)**2) / (2 * sigma**2))
    
    agar_clamped = max(0.3, params.agar_perc) 
    D_ref = 150.0 
    lam = 4.0     
    D_A = D_ref * math.exp(-lam * (agar_clamped - 1.5))
    
    D_A = min(D_A, 250.0) 
    
    u0 = min(1.0, params.initial_od / 10.0)
    
    gene = GENE_DB.get(params.gene_ko, {"mu": 1.0, "gamma": 1.0})
    final_r = r_T * gene["mu"]
    final_D = D_A * gene["gamma"]
    
    return final_r, final_D, u0

@app.post("/simulate")
async def run_simulation(params: ExperimentParams):
    r, D, u0 = calculate_math_params(params)
    
    L = 60.0 
    N = 80   
    dx = L / N
    X, Y = np.meshgrid(np.linspace(-L/2, L/2, N), np.linspace(-L/2, L/2, N))
    
    K = 1.0
    u = np.zeros((N, N))
    
    initial_colony = (X**2 + Y**2 <= 2.0**2)
    u[initial_colony] = u0 * K
    
    dt = (dx**2) / (4.5 * D) if D > 0.01 else 0.1
    time_steps = int(params.time_h / dt) + 1
    
    if time_steps > 4000:
        dt = params.time_h / 4000.0
        D = (dx**2) / (4.5 * dt)
        time_steps = 4000
    actual_dt = dt
    
    # === 新增：动画帧收集逻辑 ===
    target_frames = 50  # 目标生成 50 帧动画，避免文件过大
    save_interval = max(1, time_steps // target_frames)
    frames = []

    for step in range(time_steps):
        laplacian = (np.roll(u, 1, axis=0) + np.roll(u, -1, axis=0) + 
                     np.roll(u, 1, axis=1) + np.roll(u, -1, axis=1) - 4*u) / (dx**2)
        
        u = u + actual_dt * (D * laplacian + r * u * (1 - u / K))
        
        u[0, :] = u[1, :]; u[-1, :] = u[-2, :]
        u[:, 0] = u[:, 1]; u[:, -1] = u[:, -2]

        # 按照间隔将当前菌落状态复制并存入列表
        if step % save_interval == 0 or step == time_steps - 1:
            frames.append(u.copy())

    # === 新增：生成 GIF 并写入内存 ===
    fig, ax = plt.subplots(figsize=(6, 6))
    # 初始显示第一帧
    im = ax.imshow(frames[0], extent=[-L/2, L/2, -L/2, L/2], origin='lower', cmap='Oranges', vmin=0, vmax=K)
    ax.set_title(f'E. coli Colony | {params.gene_ko} | {params.temp} C | {params.agar_perc}% Agar')
    ax.set_xlabel("X (mm)")
    ax.set_ylabel("Y (mm)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Relative Cell Density")
    
    # 定义更新每一帧的函数
    def update(frame_data):
        im.set_data(frame_data)
        return [im]

    ani = animation.FuncAnimation(fig, update, frames=frames, interval=100, blit=True)
    writer = animation.PillowWriter(fps=10)
    
    # === 临时文件大法 ===
    # 1. 找一个系统专门放临时文件的地方，起个名字
    temp_path = os.path.join(tempfile.gettempdir(), "temp_sim.gif")
    
    # 2. 顺从它的脾气，保存到真实的硬盘路径上
    ani.save(temp_path, writer=writer)
    plt.close(fig)
    
    # 3. 瞬间以二进制方式把它读进内存
    with open(temp_path, "rb") as f:
        gif_bytes = f.read()
        
    # 4. 毁尸灭迹，把临时文件删掉，保持电脑干净
    os.remove(temp_path)
    
    return {
        "status": "success", 
        "image": base64.b64encode(gif_bytes).decode("utf-8"),
        "calc_r": round(r, 3),
        "calc_D": round(D, 2)
    }