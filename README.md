# 大肠杆菌生长模拟器 (E. coli In Silico Simulator)

这是一个基于 FastAPI 和前端 HTML 制作的偏微分方程模拟器，可以动态展示不同基因型大肠杆菌在培养皿中的生长过程。

## 如何运行
1. 安装依赖：`pip install -r requirements.txt`
2. 启动后端：`python -m uvicorn main:app --reload`
3. 双击打开 `index.html` 即可在浏览器中进行实验！


# E. coli In Silico Simulator

This is a partial differential equation (PDE) simulator built with FastAPI and a front-end HTML interface. It dynamically visualizes the growth and diffusion processes of different *E. coli* genotypes in a petri dish.

## How to Run

1. **Install dependencies:** `pip install -r requirements.txt`

2. **Start the backend server:** `python -m uvicorn main:app --reload`

3. **Launch the interface:** Double-click to open `index.html` and start your in silico experiments in the browser!