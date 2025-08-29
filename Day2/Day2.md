# 1 力学Day2
## 1.1 有心力场
对于有心力场，三维的运动方程可以转化为一维的关于$r$的方程，被极大简化
### 1.1.1 天体运动
对于天体运动，有两种处理方式，一种是从运动方程出发，推导出Binet方程；一种是从双守恒出发，即能量守恒&角动量守恒。
#### 1.1.1.1 Binet方程
从运动方程出发得到的最重要结论就是BInet方程，利用BInet方程可以得到天体运动在极坐标系下的轨迹
$$
m \ddot{r}-m \ddot{\theta}r^2=F(r)
$$
利用角动量守恒可以写为
$$
m \ddot{r}-\frac{J^2}{mr^3}=F(r)
$$
为了得到轨迹方程，消去对时间的导数
$$
dt=\frac{mr^2}{J}d\varphi
$$
再令$u=\frac{1}{r}$，则有
$$
\frac{dr}{dt}=-\frac{1}{u^2}\frac{du}{dt}=-\frac{J}{m}\frac{du}{d\varphi}
$$
$$
\ddot{r}=-\frac{J}{m} \frac{d^2u}{d\varphi^2} \frac{Ju^2}{m}=-\frac{J^2u^2}{m^2} \frac{d^2u}{d\varphi^2}
$$
带回原运动方程，令$F\left( \frac{1}{u} \right)=f(u)$可得
$$
\frac{d^2u}{d\varphi^2}+u=-\frac{mf(u)}{J^2u^2}
$$
这就是Binet方程，是$u$关于角度$\varphi$的微分方程。

对于经典的开普勒问题，即平方反比力下的运动，
$$
F(r)=-\frac{k}{r^2},\quad f(u)=-ku^2
$$
于是Binet方程化简为
$$
\frac{d^2u}{d\varphi^2}+u=\frac{km}{J^2}
$$
解为
$$
u=A\cos \varphi+\frac{km}{J^2}
$$
$$
r=\frac{1}{A\cos \varphi+\frac{km}{J^2}}=\frac{p}{1+e\cos \varphi}
$$
其中$p=\frac{J^2}{km},e=pA$，轨迹是圆锥曲线。注意这里极轴的取向，当$\varphi=0$时，$r$取到最小值。

上式解的系数A（或者e）由运动的初始状态决定，初始状态由两个守恒量E、J决定，因此离心率e由E、J决定，可以通过特殊点如近日点来求
$$
E=\frac{1}{2}m \dot{r}^2+\frac{J^2}{2mr^2}-\frac{k}{r}
$$
$$
\dot{r}=0,\quad r_{min}=\frac{p}{1+e}
$$
得
$$
e=\sqrt{ 1+\frac{2EJ^2}{mk^2} }
$$
利用圆锥曲线的性质，
$$
a=\frac{p}{1-e^2}=-\frac{k}{2E}
$$
##### 1.1.1.1.1 龙格楞次矢量
球对称势$V=-\frac{k}{r}$具有超越一般球对称性的更高级动力学对称性（由$\frac{1}{r}$导致)，这样的对称性导致了一种开普勒运动特有的守恒量LRL矢量
$$
\mathbf{A}=\mathbf{p}\times \mathbf{J}-mk \frac{\mathbf{r}}{r}
$$
>尝试证明其守恒性

研究LRL矢量有助于求解很多天体运动问题，比如轨道进动等等
$$
\mathbf{A}\cdot \mathbf{J}=\mathbf{J}\cdot\left( \mathbf{p}\times \mathbf{J}-mk \frac{\mathbf{r}}{r} \right)=-m^2k (\mathbf{r}\times \mathbf{p})\cdot \frac{\mathbf{r}}{r}=0
$$
因此$\mathbf{A}$矢量位于运动平面上，由于守恒性，可以选一特殊点考察

>LRL矢量的大小和方向
#### 1.1.1.2 从双守恒出发
$$
J=mr^2 \dot{\varphi},\quad E=\frac{1}{2}m \dot{r}^2+\frac{J^2}{2mr^2}+V(r)
$$
$$
d\varphi=\frac{J}{mr^2}dt,\quad dt=\frac{dr}{\sqrt{ \frac{2}{m}(E-V)-\frac{J^2}{m^2r^2} }}
$$
可得
$$
d\varphi=dr \frac{J}{r^2\sqrt{ 2m(E-V)-\frac{J^2}{r^2} }}=-du \frac{1}{\sqrt{ \frac{2m}{J^2}(E-V)-u^2 }}
$$
从双守恒出发的优势在于可以无需求解出完整轨道方程就得到某些特殊位置的信息，比如可以直接通过积分得到近日点的$r$是多少。
>Bertrand定理：质点在有心力运动下，仅有开普勒运动和球坐标谐振子两种情况有稳定闭合轨道（这个定理的证明运用的逐级展开近似有意思，可以去知乎上自行搜索证明过程）

#### 1.1.1.3 总结
```mermaid
graph LR
	A[天体运动] --> B{是否需要求轨道方程}
	B --> |是| C[Binet方程] 
	B --> |否| D[双守恒积分] 
	D --> E[特殊位置的信息]
```
### 1.1.2 散射
微分散射截面$\sigma$定义为
$$
\sigma(\Omega)d\Omega=\frac{单位时间内散射至立体角d\Omega 内的粒子数}{粒子入射强度I}
$$
>为什么叫微分散射截面？

$$
d\Omega=2\pi \sin \theta d\theta
$$
考虑$\rho \sim\rho+d\rho$（$\rho$称为碰撞参数）之间的入射粒子被散射到$\theta \sim \theta+d\theta$，
$$
\sigma(\theta)=\frac{\rho}{\sin \theta} \left|\frac{d\rho}{d\theta}\right|
$$
总散射截面为
$$
\sigma_{tot}=\int \sigma d\Omega=2\pi \int_{0}^\pi \sigma(\theta)\sin \theta d\theta
$$
对于一般的散射问题，要求$\rho$入射的粒子的散射角，这无需求完整轨道方程，因此最简单的就是从双守恒积分出发
#### 1.1.2.1 开普勒问题下的散射
开普勒问题下，轨道方程已知，自然就无需重新积分，对于经典的卢瑟福散射，其势能为库伦排斥势，$F=\frac{k}{r^2}$
$$
\frac{1}{r}=\frac{km}{J^2}(-1+e\cos \varphi)
$$
当$r \to \infty$时，$\varphi=\frac{\pi-\theta}{2}$，故
$$
\cos\left( \frac{\pi-\theta}{2} \right)=\sin \frac{\theta}{2}=\frac{1}{e}
$$
利用$e=\sqrt{ 1+\frac{2EJ^2}{mk^2} }$，可得卢瑟福散射截面公式
$$
\sigma(\theta)=\frac{1}{16} \frac{k^2}{E^2} \frac{1}{\sin^4 \frac{\theta}{2}}
$$
## 1.2 小振动
>数学知识补充：线性代数

多自由度系统的振动是小振动研究的重点，求解的核心就是求其本征频率和简正模/简正坐标，而求简正模的目的最终是要将坐标耦合的运动化为独立坐标的运动（即对角化K和M矩阵）

设$x_{i}$是广义坐标$q_{i}$在平衡位置$q_{i 0}$附近偏离平衡位置的位移$x_{i}=q_{i}-q_{i0}$，将动能和势能分别在平衡位置附近展开到二次项，可得
$$
T=\frac{1}{2}m_{ij}\dot{x}_{i}\dot{x}_{j},\quad V=\frac{1}{2}k_{ij}x_{i}x_{j}
$$
写成矩阵的形式为
$$
T=\frac{1}{2}\dot{X}^TM \dot{X},\quad V=\frac{1}{2}X^TKX
$$
$$
L=\frac{1}{2}\dot{X}^TM \dot{X}-\frac{1}{2}X^TKX
$$
运动方程为
$$
m_{ij}\dot{x}_{j}+k_{ij}x_{j}=0
$$

>小振动的线性代数理解

令$x_{j}=\eta_{j} e^{-i\omega t}$，代入
$$
-m_{ij}\omega^2\eta_{j}+k_{ij}\eta_{j}=0\Rightarrow(K-M\omega^2)\eta=0
$$
要$\eta$有非零解，则可得久期方程
$$
|K-\omega^2M|=0
$$
由于K和M的正定性，线性代数上可以证明这个关于$\omega^2$的方程有s个正根（对应s个本征频率，可能有简并），s为系统的自由度。对于解$\omega_{i}$，带回原方程可以求出其非0本征矢量$\eta^{(i)}$，这个本征矢量可以用来对角化K和M矩阵：

$$
\eta^{(j)^T}(\omega_{i}^2M-K)\eta^{(i)}=0,\quad \eta^{(i)^T}(\omega_{j}^2M-K)\eta^{(j)}=0
$$
利用矩阵K和M的对称性可得
$$
(\omega_{i}^2-\omega_{j}^2)\eta^{(j)^T}M\eta^{(i)}=0
$$
当$\omega_{i}\ne\omega_{j}$时，有正交关系$\eta^{(j)^T}M\eta^{(i)}=0$；当存在简并时，可以先找一组线性无关解$B^{(1)}\dots B^{(r)}$，使
$$
B^{(1)^T}MB^{(1)}=0
$$
再令$\eta^{(1)}=B^{(1)}$，$\eta^{(2)}=B^{(2)}-\alpha \eta^{(1)}$，$\eta^{(3)}=B^{(2)}-\alpha \eta^{(2)}$，以此类推，构造出的所有$\eta$满足正交关系

于是令$A_{ji}=\eta_{j}^{(i)}$，$A$称为模态矩阵（未单位化），有$A^TMA,A^TKA$均为对角矩阵，分别记为$\tilde{M},\tilde{K}$，故做变换$X=AQ$，代入拉式量L中有
$$
L=\frac{1}{2}\dot{Q}^T \tilde{M}\dot{Q}-\frac{1}{2}Q^T \tilde{K}Q
$$
成功化为了独立坐标运动，其中Q称为简正模（或简正坐标），可以通过$A^{-1}X$求得

每个简正模$Q$的解容易求得
$$
Q_{i}(t)=C_{i}\cos \omega_{i}t+D_{i}\sin \omega_{i}t
$$
则
$$
x_{j}(t)=\sum_{i}A_{ji}(C_{i}\cos \omega_{i}t+D_{i}\sin \omega_{i}t)
$$
这就是多自由度系统小振动问题的一般解法

而在实际应用中，有时体系自由度比较多，写出运动方程比较复杂，我们可以采用猜解法，即直接猜出独立坐标运动对应的是哪些运动。

### 1.2.1 受迫振动和阻尼振动
$$
m \ddot{x}+kx=F(t)=f\cos(\gamma t+\beta)
$$
解得
$$
x=a\cos(\omega t+\alpha)+\frac{f}{m(\omega^2-\gamma^2)}\cos(\gamma t+\beta)
$$
>共振情况下的解

>欠阻尼、过阻尼、临界阻尼

## 1.3 刚体运动
一般的刚体平面平行运动就不多赘述，重点考虑刚体的定点转动

描述刚体的定点转动一般采用两套坐标架，一套是实验室系$K$，一套是固连于刚体上的坐标架$K'$，对于任意矢量$\mathbf{A}$，
$$
\mathbf{A}=A_{1}\mathbf{e}_{1}+A_{2}\mathbf{e}_{2}+A_{3}\mathbf{e}_{3}=A_{1}'\mathbf{e}_{1}+A_{2}'\mathbf{e}_{2}+A_{3}'\mathbf{e}_{3}
$$
记列矢量
$$
A=\left(\begin{matrix}
A_{1}\\A_{2}\\A_{3}
\end{matrix}\right),\quad A'=\left(\begin{matrix}
A_{1}'\\A_{2}'\\A_{3}'
\end{matrix}\right)
$$
二者之间由转动矩阵$U$联系，$A=UA'$，$U$可由
$$
(\mathbf{e}_{1}',\mathbf{e}_{2}',\mathbf{e}_{3}')=(\mathbf{e}_{1},\mathbf{e}_{2},\mathbf{e}_{3})U
$$
推出

具体的描述刚体转动的程度可以通过欧拉角来描述，如下图
![[欧拉角示意图.png]]{:height="100px" width="400px"}
$\psi$为自转角，$\phi$为进动角，$\theta$为章动角，可以推出角速度在体坐标架$K'$下的分量与欧拉角的关系
$$
\begin{cases}
\Omega_{1}=\sin \theta \sin \psi \dot{\phi}+\cos \psi \dot{\theta}\\\Omega_{2}=\sin \theta \cos \psi \dot{\phi}-\sin \psi \dot{\theta}\\\Omega_{3}=\cos \theta \dot{\phi}+\dot{\psi} 
\end{cases}
$$
之所以如此倾向于将角动量用体坐标架表示，是因为在刚体动力学里，我们希望刚体转动惯量是固定不变的量，因此应采用体坐标架展开。（注意这里始终是在惯性系里讨论的，从没有换过系）

### 1.3.1 刚体动力学
讨论能量和角动量

取质心为体坐标架$K'$的原点，刚体动能为
$$
\begin{aligned}
T&=\frac{1}{2}\int \rho \mathbf{v}^2dV=\frac{1}{2}\int dm(\mathbf{v}_{c}+\mathbf{\omega}\times \mathbf{R})^2\\&=\frac{1}{2}\int dmv_{c}^2+\int dm\mathbf{v}_{c}\cdot(\mathbf{\omega}\times \mathbf{R})+\frac{1}{2}\int dm(\mathbf{\omega}\times \mathbf{R})^2
\end{aligned}
$$
第一项为刚体平动动能，第二项为0，第三项为转动动能，对于转动动能可以写为
$$
\frac{1}{2}\int dm(\omega^2R^2-(\omega \cdot \mathbf{R})^2)
$$
定义转动惯量张量
$$
\overleftrightarrow{I}=\int dm(R^2\mathbf{1}-\mathbf{R}\mathbf{R})
$$
或者用矩阵元的形式写为
$$
I_{ij}=\int dm(R^2\delta_{ij}-R_{i}R_{j})
$$
正如前面所说，我们希望$\overleftrightarrow{I}$是一个固定不变的量，因此$\mathbf{R}$展开时应用体坐标架

转动动能用转动惯量张量表示为
$$
T_{rot}=\frac{1}{2}\mathbf{\omega}\cdot \overleftrightarrow{I}\cdot \mathbf{\omega}
$$
角动量选取体坐标架原点为参考点可得
$$
\mathbf{M}=\int dm\mathbf{R}\times(\omega \times \mathbf{R})=\overleftrightarrow{I}\cdot \mathbf{\omega}
$$
由于惯量张量是实对称矩阵，通过线性代数可以证明，转动坐标系后可以使转动惯量矩阵对角化，这是的坐标架三根轴称为惯量主轴
对角化后动能和转动惯量都简化很多
$$
M_{i}=I_{i}\Omega_{i},\quad T=\sum_{i=1}^3\frac{1}{2}I_{i}\Omega_{i}^2
$$
### 1.3.2 刚体转动的Euler方程
利用
$$
\frac{d\mathbf{M}}{dt}=\mathbf{K}
$$
其中$\mathbf{K}$为总外力矩，则在体坐标架取为惯量主轴的情况下可得Euler方程
$$
\begin{cases}
I_{1} \frac{d\Omega_{1}}{dt}+(I_{3}-I_{2})\Omega_{2}\Omega_{3}=K_{1}'\\I_{2} \frac{d\Omega_{2}}{dt}+(I_{1}-I_{3})\Omega_{3}\Omega_{1}=K_{2}'\\I_{3} \frac{d\Omega_{3}}{dt}+(I_{2}-I_{1})\Omega_{1}\Omega_{2}=K_{3}' 
\end{cases}
$$
>陀螺进动


# 2 例题
1.传统天体：发射航天器
![[发射航天器.png]]
2.散射问题（喜欢考）
汤川势：从带电粒子在库伦场中的散射出发可以得到著名的卢瑟福公式，现在把库伦势换成汤川势
$$
U(r)=-\alpha\frac{ e^{-r/a}}{r},\quad a>0,\quad \alpha>0
$$
考虑$1/a$是个小量
(1)写出质点在汤川势下的运动方程
(2)给出系统一维有效势，定性描述在不同能量和角动量下运动轨道的特性（即有界还是无界） 
(3)假设轨道是半径为$\rho$的近似圆轨道，证明近心点每个周期进动大约$\pi \rho^2/a^2$
(4)考虑质点在汤川势下发生散射，求相应散射截面微分公式

3.有点难度的散射问题
![[球方势散射.png]]
4.质量为$m$的矩形薄板，四角连着劲度系数为$k$的完全相同的弹簧，矩形两边长度分别为a和b，质心被限定仅能沿垂直方向运动，重力加速度g，求体系的本征频率（提示：可以用猜解的方式直接得到答案）


5.难集题目
![[多质点振动问题.png]]{:height="100px" width="400px"}
(1)如上图所示，6个质量为m的小球串在光滑圆环上，彼此间用劲度系数为$k$的弹簧相连，当均在平衡位置时，弹簧处于原长，通过猜解求出体系的本征频率以及各个本征频率对应的本征矢量（即各振幅的比例关系）
(2)将系统扩充到N个质点和弹簧交替连接，求出其本征频率以及各个频率对应的简并情况，可以将其与上一问中N=6相对应。

6.线性代数练习题
![[线性代数练习题.png]]

7.**自由**刚体定点转动大赏
(1)对于对称刚体$I_{1}=I_{2}$，求其$\omega_{1},\omega_{2}$与时间的关系，可以自己定义一些常数
(2)对于$I_{1}=I_{2}=2I_{3}$，设刚体自转$I_{3}$轴角速度为$\dot{\psi}$，自转轴与角动量方向夹角为$\theta$，求进动角速度$\varphi$
(3)一个匀质薄圆盘绕其质心转动，开始时瞬时转轴与盘面法线夹角为$\alpha$，转动角速度为$\omega_{0}$，求进动角速度$\dot{\phi}$，=以及进动轴与盘面法线的夹角$\theta$

