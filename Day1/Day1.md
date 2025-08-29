# 1 力学Day1
## 1.1 变分法和最小作用量原理
泛函（函数的函数）：$S[y]=\int_{x_0}^{x_1}dxF(y,y',x)$
求泛函极值的方法：变分法
记$S[y]$取极值的轨道为$y_c(x)$，引入对$y_c(x)$的微小偏离$\delta y(x)$，这就是轨道$y_c(x)$的变分，一般我们采取固定端点条件：$\delta y(x_0)=\delta y(x_1)=0$
>**变分和微分的区别**：
>>1. 变分：函数形式的变化引起$y(x)$的变化，等x变分即$\delta y(x)=y'(x)-y(x)$，因此变分是x的函数
>>2. 微分：自变量变化引起$y(x)$的变化，$dy=\frac{dy}{dx}dx$，微分是一个数而不是一个函数 

**变分法**:
$$
\begin{align*}
    \delta S&=\int_{x_0}^{x_1}\delta F(y,y',x)dx\\&=\int_{x_0}^{x_1}(\frac{\partial F}{\partial y}\delta y+\frac{\partial F}{\partial y'}\delta y')dx\\&=\int_{x_0}^{x_1}(\frac{\partial F}{\partial y}\delta ydx+\frac{\partial F}{\partial y'}d(\delta y))\\&=\frac{\partial F}{\partial y'}\delta y\bigg|_{x_0}^{x_1}+\int_{x_0}^{x_1}\delta y(\frac{\partial F}{\partial y}-\frac{d}{dx}(\frac{\partial F}{\partial y'}))dx\\&=\int_{x_0}^{x_1}\delta y(\frac{\partial F}{\partial y}-\frac{d}{dx}(\frac{\partial F}{\partial y'}))dx=0
\end{align*}
$$
>**E-L方程**：$\frac{\partial F}{\partial y}-\frac{d}{dx}(\frac{\partial F}{\partial y'})=0$

**最小作用量原理**：$S=\int_{t_0}^{t_1}Ldt=\int_{t_0}^{t_1}(T-V)dt$要取到最小值
$$\delta S=0\Rightarrow\frac{\partial L}{\partial q}-\frac{d}{dt}(\frac{\partial L}{\partial \dot{q}})=0$$
>拉格朗日乘子法
## 1.2 约束
约束方程 $f(\vec{r}_1,\dots,\vec{r}_n;\dot{\vec{r}}_1,\dots,\dot{\vec{r}}_n,t)=0$
### 1.2.1 约束的分类
* 完整约束：约束方程可化为速度无关形式 $f(\vec{r},t)=0$
* 非完整约束：约束方程不能化为速度无关形式
* 运动约束：约束方程与速度有关（可以积分的属于完整约束，不能积分的属于非完整）
* 定常约束（稳定约束）：约束方程不显含时间
>__Therothm__：判断是否完整约束: $\omega\bigwedge d\omega=0$
### 1.2.2 自由度和广义坐标
系统由N个坐标 $(u_1,\dots,u_N)$ 描述，有m个完整约束，则其中只有s=N-m个是独立坐标，这s个坐标不一定要从原来的N个坐标中选取，可以选取新坐标 $(q_1,\dots,q_s)$ ，这就是广义坐标(注意：如果还有非完整约束，独立坐标的个数不能减少，减少的是独立的坐标无穷小变换的个数)

$$u_i=u_i(q_1,\dots,q_t)$$
$$\dot{u_i}=\frac{\partial u_i}{\partial q_k}\dot{q_k}+\frac{\partial u_i}{\partial t}$$

如果是非完整约束，有经典Lagrange关系：
$$
\begin{cases}
    \frac{\partial \dot{u_i}}{\partial\dot{q_k}}=\frac{\partial u_i}{\partial q_k}\\ 
    \frac{d}{dt}(\frac{\partial u_i}{\partial q_k})=\frac{\partial \dot{u_i}}{\partial q_k}
\end{cases}
$$
这对于Lagrange方程的推导很有用。

## 1.3 拉格朗日方程
### 1.3.1 虚功原理和达朗贝尔原理
真实位移：同时满足运动方程和约束方程
虚位移（等时变分，因此用$\delta$表示）：满足瞬时约束（$\delta t=0$)的位移，只受约束限制，与运动方程无关
>实位移：$d\mathbf{r}_i=\sum_j\frac{\partial\mathbf{r}_i}{\partial q_j}dq_j+\frac{\partial \mathbf{r}_i}{\partial t}dt=\dot{\mathbf{r}}_{i}dt$
>虚位移：$\delta \mathbf{r}_i=\sum_j\frac{\partial \mathbf{r}_i}{\partial q_j}\delta q_j$

>下面的推导中都将采用Einstein求和法则

一般实位移不是虚位移中的一个，只有定常约束才是。
完整约束对虚位移的约束可以写为
$$
f_{j}(\mathbf{r},t)=0\Rightarrow \frac{ \partial f_{j} }{ \partial \mathbf{r}_{i} } \cdot \delta \mathbf{r}_{i}=0\Rightarrow \mathbf{B}_{ji}\cdot \delta \mathbf{r}_{i}=0
$$
而对于非完整约束情况就比较复杂了，我们考虑比较简单的线性非完整约束
$$
B_{jk}\dot{q}_{k}+B_{j0}=0,\quad B_{jk}=B_{jk}(q_{1},q_{2},\dots,q_{s},t)
$$
赫兹-霍尔德定理给出，变分$\delta q_{k}$满足的关系可由微分方程中将d替换为$\delta$得到，
$$
B_{jk}\delta q_{k}=0
$$
>虚功原理：理想约束下，力学系统处于平衡状态的必要条件为$\sum_{i=1}^N\mathbf{F}_{i}\cdot \delta \mathbf{r}_{i}=0$
>达朗贝尔原理：理想约束下，真实运动满足$\sum_{i=1}^N(\mathbf{F}_{i}-m_{i}\ddot{\mathbf{r}}_{i})\delta \mathbf{r}_{i}=0$，

### 1.3.2 E-L方程
从达朗贝尔原理出发导出E-L方程：
若系统只受到完整约束，则可以选取相互独立的广义坐标$q_{k},\quad k=1,2,\dots,s$，
$$
\delta \mathbf{r}_{i}=\frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} } \delta q_{k}
$$
代入达朗贝尔原理
$$
\left( \mathbf{F}_{i}\frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} } -m_{i}\ddot{\mathbf{r}}_{i}\frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} }  \right)\delta q_{k}=0
$$
定义广义力
$$
Q_{k}=\mathbf{F}_{i}\cdot \frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} }
$$
再利用经典Lagrange关系
$$
\begin{cases}
    \frac{\partial \dot{u_i}}{\partial\dot{q_k}}=\frac{\partial u_i}{\partial q_k}\\ 
    \frac{d}{dt}(\frac{\partial u_i}{\partial q_k})=\frac{\partial \dot{u_i}}{\partial q_k}
\end{cases}
$$
可以将方程的第二项变形
$$
\begin{aligned}
				m_{i}\ddot{\mathbf{r}}_{i}\frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} } &=m_{i}\left[\frac{d}{dt}\left( \dot{\mathbf{r}}_{i}\frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} }  \right)-\dot{\mathbf{r}}_{i}\frac{d}{dt}\left( \frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} }  \right)\right]\\&=m_{i}\left[\frac{d}{dt}\left( \dot{\mathbf{r}_{i}}\frac{ \partial \dot{\mathbf{r}_{i}} }{ \partial \dot{q_{k}} }\right)-\dot{\mathbf{r}_{i}}\frac{ \partial  \dot{\mathbf{r}_{i}} }{ \partial q_{k} }   \right]\\&=\frac{d}{dt}\left( \frac{ \partial T }{ \partial \dot{q_{k}} }  \right)-\frac{ \partial T }{ \partial q_{k} } 
\end{aligned}
$$
于是可得
$$
Q_{k}=\frac{d}{dt}\left( \frac{ \partial T }{ \partial \dot{q_{k}} }  \right)-\frac{ \partial T }{ \partial q_{k} }
$$
这是一般形式的E-L方程，若力$\mathbf{F}$为保守力，对应势能V，则广义力可以写为
$$
Q_{k}=\mathbf{F}_{i}\cdot \frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} }=-\frac{ \partial V }{ \partial \mathbf{r}_{i} }  \cdot \frac{ \partial \mathbf{r}_{i} }{ \partial q_{k} } =-\frac{ \partial V }{ \partial q_{k} }
$$
则可令Lagrange量$L=T-V$，
$$
\frac{d}{dt}\left(\frac{\partial L}{\partial \dot{q}_{k}}\right)-\frac{\partial L}{\partial q_{k}}=0
$$
若系统受到保守力以外的力，可以将势函数放入$L$，其他力放在广义力$Q_{k}$中
$$
\frac{d}{dt}\left(\frac{\partial L}{\partial \dot{q}_{k}}\right)-\frac{\partial L}{\partial q_{k}}=Q_{k}
$$
和前面最小作用量得到的结果对比可见，对于完整约束的保守力系统，最小作用量原理成立。

容易发现$L$的选取不是唯一的，从最小作用量原理出发，
$$
S=\int_{t_{1}}^{t_{2}}L(q,\dot{q},t)dt,\quad S'=\int_{t_{1}}^{t_{2}}L'(q,\dot{q},t)dt
$$
当$L$满足
$$
L'(q,\dot{q},t)=L(q,\dot{q},t)+\frac{d}{dt}f(q,t)
$$
时，有
$$
S'-S=\left.f(q,t)\right|_{t_{1}}^{t_{2}}
$$
由于变分固定端点
$$
\delta S'-\delta S=\frac{ \partial f }{ \partial q } \delta q|_{t_{2}}-\frac{ \partial f }{ \partial q } \delta q|_{t_{1}}=0
$$
因此L可以添加任意一个函数$f(q,t)$对时间的全导数项。
## 1.4 对称性和守恒量
诺特定理告诉我们，对称性总是对应于守恒量。

>对称性：系统在某一变换下不变

1. 时间平移不变性$\sim$能量守恒
2. 空间平移不变性$\sim$动量守恒
3. 空间转动不变性$\sim$角动量守恒

Lagrange方程带给我们的最直接的守恒量是可遗坐标对应的广义动量守恒，即当$L(q,\dot{q},t)$不显含某广义坐标$q_{i}$时，其广义动量$p_{i}=\frac{ \partial L }{ \partial q_{i} }$守恒。

## 1.5 狭义相对论下的最小作用量原理
在狭义相对论下，不同参考系之间的变换遵循Lorenz变换，下面我们取自然坐标系$c=1$。

定义四矢量为满足Lorenz变换的矢量，而Lorenz变换下不变的就是标量。引入逆变、协变四矢量
>逆变四矢量：$x^0=t,x^1=x,x^2=y,x^3=z$
>协变四矢量：$x_{0}=x^0,x_{i}=-x^i(i=1,2,3)$

逆变和协变之间通过度规矩阵$g_{\mu \nu}$连接
$$
x^\mu=g^{\mu \nu}x_{\nu},\quad x_{\mu}=g_{\mu \nu}x^\nu
$$
$$
g^{00}=g_{00}=1,\quad g^{ii}=g_{ii}=-1
$$
其他矩阵分量为0，不同参考系下的逆变矢量通过洛伦兹变换矩阵$\Lambda^\mu_{ \nu}$所连接
$$
x'^\mu=\Lambda^\mu_{\nu}x'^\nu
$$
其中洛伦兹矩阵为
$$
\Lambda^\mu_{\nu}=\left(\begin{matrix}
\gamma&-\gamma \beta& & \\-\gamma \beta&\gamma & & \\& & 1& &\\& & & 1
\end{matrix}\right)
$$
上式写成矩阵形式为
$$
X'=\Lambda X
$$

>逆变协变矢量指标缩并规则：可以理解为靠近的一上一下求和求掉了

Lorenz标量（不变量）：即在Lorenz变换下不变的量，往往在处理相对论问题中有奇效

最经典的不变量为时空间隔$t^2-\mathbf{x}^2=x^\mu x_{\mu}$，
$$
x^\mu x_{\mu}=x^\mu g_{\mu \nu}x^\nu=X^TGX
$$
在Lorenz变换后
$$
x'^\mu x'_{\mu}=X'^TGX'=X^T\Lambda^T G\Lambda X=X^TGX
$$
因此时空间隔Lorenz不变等价于洛伦兹变换满足$\Lambda^TG\Lambda=G$

>广义Lorenz矩阵

>任意$A^\mu B_{\mu}$都是Lorenz不变量

### 1.5.1 相对论下的作用量
作用量也应为Lorenz不变量，故猜想其可以由Lorenz不变量构成

$$
ds^2=dx^\mu dx_{\mu}=dt^2-d\mathbf{x}^2
$$
对于一个小时空间隔，其作用量可以猜为
$$
dS=\alpha ds
$$
去掉平方是为了保持线性可加性，于是一个个小时空间隔拼接起来可得
$$
S=\alpha \int ds=\alpha \int \sqrt{ 1-\mathbf{v}^2 }dt
$$
可以通过退化回到非相对论情形下的作用量来确定待定系数$\alpha$，令$|\mathbf{v}|\ll1$
$$
S=\alpha \int\left( 1-\frac{\mathbf{v}^2}{2} \right)dt
$$
经典情形下的作用量为
$$
S=\int \frac{1}{2}m\mathbf{v}^2dt
$$
由于$S$之间允许相差一个$f(q,t)$，因此可得$\alpha=-m$，于是得到了狭义相对论下的Lagrange量
$$
L=-m\sqrt{ 1-\mathbf{v}^2 }
$$
广义动量
$$
\mathbf{p}=\frac{ \partial L }{ \partial \mathbf{v} } =\frac{m\mathbf{v}}{\sqrt{ 1-\mathbf{v}^2 }}
$$
能量
$$
E=\mathbf{v}\frac{ \partial L }{ \partial \mathbf{v} } -L=\frac{m}{\sqrt{ 1-\mathbf{v} ^2}}
$$
对于无势场的情况，有守恒量
$$
\frac{d}{dt}\mathbf{p}=0,\quad \frac{dE}{dt}=0
$$
能量E和动量$\mathbf{p}$构成逆变四矢量$P^\mu$，E和$-\mathbf{p}$构成协变四矢量$P_{\mu}$，可得Lorenz不变量
$$
P^\mu P_{\mu}=E^2-\mathbf{p}^2=m^2
$$
### 1.5.2 四矢量表达E-L方程
利用$S=-m\int ds=-m\int \sqrt{ dx^\mu dx_{\mu} }$，变分可得
$$
\begin{aligned}
	\delta S&=-m\int \delta \sqrt{ dx^\mu dx_{\mu} }=-m\int d \delta x^\mu \frac{dx_{\mu}}{ds}\\&=-m\left[ \left.\delta x^\mu\frac{ dx_{\mu}}{ds}\right|_{1}^2-\int \delta x^\mu  \frac{d^2x_{\mu}}{ds^2}ds \right]\\&=m\int \delta x^\mu  \frac{d^2x_{\mu}}{ds^2}ds\\&=0
\end{aligned}
$$
可得E-L方程为
$$
\frac{d^2x_{\mu}}{ds^2}=0
$$
这是运动方程的四维协变形式，代入$\mu=0,1,2,3$可得
$$
\frac{d}{dt}\mathbf{p}=0,\quad \frac{dE}{dt}=0
$$
>电磁学下的最小作用量原理
## 1.6 补充
>解微分方程、小量近似 

# 2 例题
1.一密度为$\rho$，质量为$M$的匀质物体，P为物体表面上某一点，求使P点引力最大的表面形状（卓越面试题）

2.自然单位制下，四动量为 $(E,\vec{p})$ (国际单位制下为$(E/c,\vec{p})$，容易转换)，$\vec{q}$ 是任意的三矢量，可以认为存在对应的四矢量$(q^0,\vec{q})$ ，证明：$2E\delta^{(3)}(\vec{p}-\vec{q})$ 是洛伦兹不变量。（提示：【1】$\delta$ 函数的性质需要在积分意义下理解 【2】积分微元的变换由雅可比行列式连接【3】注意质壳关系$p^\mu p_{\mu}-m^2=0$）

3.弯曲时空中粒子的测地线（不要被名字吓到，其实很简单）
按照广义相对论观点，一个外加的引力场可以用一个时空依赖的度规张量场$g_{\mu\nu}(x)$（为对称矩阵）来刻画，这时一个相对论性粒子在其中的作用量仍可以写为 $S=-mc\int ds$，只是$ds^2=g_{\mu\nu}(x)dx^{\mu}dx^{\nu}$，试仿照讲义中的做法求出协变形式的运动方程（最好变形为对称的形式）。

4.39届复赛题（数学知识补充：解微分方程——特解通解、常数变易法）
![[39届复赛第五题.png]]
5.技巧练习：小量近似
光子静质量测量：设光子有静质量$\mu$，则电荷$q$产生的电场为$\mathbf{E}=\frac{q\mathbf{r}}{4\pi \varepsilon_{0}}\left( \frac{\mu}{r^2}+\frac{1}{r^3} \right)e^{-\mu r}$。
(1) 求电荷$q$造成的电势$U_{q}(r)$
(2) 求均匀带电$Q$的半径为$R$的球面在离圆心r处的电势$U_{Q}(r)$
(3) 内外球壳半径分别为$R_{1},R_{2}(R_{1}<R_{2})$，外球壳初始带电，现将两球壳短接，如下图所示
![[两球壳短接.png]]
平衡后，外球壳带电$Q_{1}$，内球壳带电$Q_{2}$，已知光子静质量很小，满足$\mu R_{1}\ll 1$
(3.1) 求$\beta=\frac{Q_{2}}{Q_{1}}$
(3.2) 已知$R_{1}=1.5m,R_{2}=0.5m,\beta<10^{-10}$，求光子静质量$\mu$的上限