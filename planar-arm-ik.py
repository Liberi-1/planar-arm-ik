import numpy as np

def fk(l,angles):  #正运动学求出各关节位置
    l=np.asarray(l,dtype=float)
    angles=np.asarray(angles,dtype=float)
    pts=[np.array([0.0,0.0])]   #建立二维数组储存x和y分量
    theta=0.0
    for i in range(len(l)):
        theta+=angles[i]
        pts.append((pts[-1])+l[i]*np.array([np.cos(theta),np.sin(theta)]))
    return np.array(pts)   #返回各节点坐标，最后一个是末端


def compute_x(target,ee_pos):   #求位移
    e=np.asarray(target,dtype=float)-np.asarray(ee_pos,dtype=float)   #将输入参数转化为数组
    return e

def x_to_v(e,dt,v_max):   #求速度
    v=e/dt
    n=np.linalg.norm(v)   #求出v的大小
    if n<=v_max:
        return v
    else:   #大于最大速度
        return (v/n)*v_max   #v的方向乘最大速度

def jacobian(l,angles):   #求雅可比矩阵
    l=np.asarray(l,dtype=float)
    angles=np.asarray(angles,dtype=float)
    n=len(l)
    J=np.zeros((2,n))   #定义J为2xn的矩阵，对应2个自由度，n个关节

    theta=0
    for i in range(n):
        theta+=angles[i]
        for j in range(i+1):
            J[0,j]-=l[j]*np.sin(theta)
            J[1,j]+=l[j]*np.cos(theta)

    return J

def pseudo_inverse(J):   #求逆/伪逆（非方阵）
    J_inv=J.T @ np.linalg.inv(J @ J.T)
    return J_inv

def v_to_w(v,J):   #满秩公式法
    J_inv=pseudo_inverse(J)
    w=J_inv @ v
    return w

def SVD(J):   #求奇异值
    s=np.linalg.svd(J,compute_uv=False)   #只求奇异值，不算U、V
    return s

def LS(J,v):   #最小二乘
    U,s,V=np.linalg.svd(J,full_matrices=False)
    if s[-1]<1e-8:
        raise np.linalg.LinAlgError("Approaching singularity, please switch to DLS.")   #防止精确奇异时1/0崩掉
    S=np.diag(s)
    w=V.T @ np.linalg.inv(S) @ U.T @ v
    return w    

def DLS(J, v, lam):   #阻尼最小二乘
    U, s, V = np.linalg.svd(J,full_matrices=False)
    S_D = np.diag(s / (s**2 + lam**2))     # LS 是 1/s；DLS 是 s/(s²+λ²)
    return (V.T @ S_D) @ U.T @ v

def w_to_angles(angles,w,dt,w_max):   #积分求出新角度
    w_applied=np.clip(w,-w_max,w_max)   #关节级饱和
    return angles+w_applied*dt,w_applied   #返回新角度+实际应用的角速度

def ik_step(l,angles,target,dt,v_max,w_max,lam,method='dls'):
    ee=fk(l,angles)[-1]
    e=compute_x(target,ee)
    v=x_to_v(e,dt,v_max)
    J=jacobian(l,angles)
    S=SVD(J)
    lam_eff=0.05*S[0]   #对阻尼做归一化，使其跟着最大奇异值变化
    w=LS(J,v) if method=='ls' else DLS(J,v,lam_eff)
    return w_to_angles(angles,w,dt,w_max)