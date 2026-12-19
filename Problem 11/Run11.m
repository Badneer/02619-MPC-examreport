%% 02619 Problem 11 | Run from <repository>/Problem 11
% Requires Models61.mat, Problem 7 qpsolver, Control System and Optimization toolboxes.
% Test both P4 and P5 controllers against identical physical plant scenarios.
clear; clc
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
addpath(fullfile(root,'Problem 7'));
d=load(fullfile(root,'Problem 6','Models61.mat'));
assert(d.Ts==4,'This experiment assumes Ts=4 s');
Ts=4; N=60; n=300; dt=0.25;
t=(0:n-1)*Ts;
ref=[2*(t<900);zeros(1,n)]; % current setpoint held over each horizon
us=[300;300]; low=[-1;-.05]; high=[1.5;.05];
L=repmat(low,N,1); Bnd=repmat(high,N,1);
rng(1,'twister');
V = randn(n,34);
measurement=.1*V(:,1:2)';
% Common OU deviations, plus a permanent +10 step in F3 at t=480 s.
flow=zeros(2,16*n+1);
for k=1:n
    noise=reshape(V(k,3:end),2,16);
    for l=1:16
        h=16*(k-1)+l;
        flow(:,h+1)=(1-dt/60)*flow(:,h)+5*sqrt(dt/30)*noise(:,l);
    end
end
flow(1,:)=flow(1,:)+10*((0:16*n)*dt>=480);
makeMovies=true; % false for a faster run
results11=cell(2,2,3); stats=zeros(12,10); row=0;
for id=4:5
    % Stationary augmented estimators from Problem 6.3.
    if id==4
        [A,F,C,D]=ssdata(d.sysIdentified_d);
        assert(norm(D,inf)<1e-10);
        J=pinv(C);
        Q=blkdiag(.05^2*(J*J'),.02^2*eye(2));
        A=blkdiag(A,eye(2)); C=[C eye(2)];
    else
        E=[d.sysPC_d.B(:,3:4);zeros(2)];
        A=[d.AdSDE E;zeros(2,6) eye(2)];
        F=d.BdSDE; C=[d.CdSDE zeros(2)];
        Q=blkdiag(d.QdSDE,.25^2*eye(2));
    end
    F=[F;zeros(2)]; Rv=d.Rdiscrete;
    P=dare(A',C',(Q+Q')/2,Rv);
    K=P*C'/(C*P*C'+Rv);
    m=mpcDesign(A,F,C,N,eye(2),.01*eye(2),.1*eye(2),-us,500-us,[10;10],.1,2);
    m.factor=chol(m.H);
    for plant=1:2
        for mode=8:10
            fprintf('P%d, plant %d, MPC %d\n',id,plant,mode);
            x=zeros(4,1); xp=zeros(size(A,1),1); prev=zeros(2,1);
            Z=zeros(2,n); Y=Z; Est=Z; Flow=Z; slack=Z;
            for k=1:n
                Z(:,k)=x(1:2)/380.1327;
                Y(:,k)=Z(:,k)+measurement(:,k);
                xhat=xp+K*(Y(:,k)-C*xp);
                Est(:,k)=C*xhat;
                R=repmat(ref(:,k),N,1);
                [u,slack(:,k)]=firstMove(mode,m,xhat,prev,R,L,Bnd);
                Flow(:,k)=us+u;
                xp=A*xhat+F*u;
                prev=u;
                for l=1:16
                    h=16*(k-1)+l;
                    x=advance(x,u,flow(:,h),dt,plant,d.xis(1:4));
                end
            end
            moves=diff([us Flow],1,2);
            if mode>8
                assert(max(abs(moves(:)))<=10+1e-5 && min(Flow(:))>=-1e-5 && max(Flow(:))<=500+1e-5);
            end
            excess=max(max(Z-high,low-Z),0);
            iae=Ts*sum(abs(Z-ref),2);
            row=row+1;
            stats(row,:)=[id plant mode iae' max(abs(moves(:))) max(excess,[],2)' sum(abs(moves),2)'];
            results11{id-3,plant,mode-7}=struct('Z',Z,'Y',Y,'Est',Est,'F',Flow,...
                'moves',moves,'excess',excess,'predictedSlack',slack);
        end
        save(fullfile(folder,'Results11.mat'),'results11','stats','t','ref','flow','measurement');
        render11(folder,id,plant,t,ref,results11,makeMovies);
    end
end
metrics=array2table(stats,'VariableNames',{'Model','Plant1Lin2Nonlin','MPC','IAE1','IAE2',...
    'MaxAbsMove','MaxLevelExcess1','MaxLevelExcess2','TV1','TV2'});
disp(metrics)
writetable(metrics,fullfile(folder,'Metrics11.csv'));

function x=advance(x,u,d,dt,plant,xs)
% Mass deviations. Same Euler grid for both plants. Parameters from Problem 2.
q0=[290;350;110;140];
if plant==1
    q=x.*(1.2272^2*981./(380.1327*q0));
else
    assert(all(xs(:)+x>0),'Empty tank: check scenario');
    q=1.2272*sqrt(2*981*(xs(:)+x)/380.1327)-q0;
end
x=x+dt*([.6*u(1)+q(3);.7*u(2)+q(4);.3*u(2)+d(1);.4*u(1)+d(2)]-q);
end

function [u,s]=firstMove(mode,m,xhat,prev,R,L,Bnd)
s=zeros(2,1);
if mode==10
    o=mpcCompute(m,xhat,prev,R,zeros(2*m.N,1),L,Bnd);
    u=o.u; s=o.S(1:2)+o.T(1:2);
    return
end
g=m.Mz*(R-m.PhiX*xhat)+m.Mdu*prev;
if mode==8
    U=-(m.factor\(m.factor'\g));
else
    p=m.I0*prev;
    [U,info]=qpsolver(m.H,g,m.lb,m.ub,m.Lambda,p-m.maxMove,p+m.maxMove,repmat(prev,m.N,1));
    assert(info.exitflag>0,'MPC 9 solver failed');
end
u=U(1:2);
end

function render11(folder,id,plant,t,r,results,makeMovies)
names={'Linear','Nonlinear'};
base=fullfile(folder,sprintf('P%d_%s',id,names{plant}));
fig=figure('Name',base,'Position',[30 30 960 720]);
tiledlayout(2,2); lines=gobjects(4,3); y=cell(4,3);
labels={'Tank 1 deviation [cm]','Tank 2 deviation [cm]','F1 [cm^3/s]','F2 [cm^3/s]'};
for i=1:4
    nexttile; hold on; grid on
    for j=1:3
        o=results{id-3,plant,j}; data=[o.Z;o.F]; y{i,j}=data(i,:);
        if i<=2
            lines(i,j)=plot(t,y{i,j},'LineWidth',1.25);
        else
            lines(i,j)=stairs(t,y{i,j},'LineWidth',1.25);
        end
    end
    if i<=2
        stairs(t,r(i,:),'k--');
        if i==1, yline(1.5,'r:'); else, yline(.05,'r:'); yline(-.05,'r:'); end
    end
    xline(480,'k:'); xlim([0 1200]); ylim manual
    xlabel('Time [s]'); ylabel(labels{i})
    if i==1, legend(lines(i,:),'MPC 8','MPC 9','MPC 10','Location','best'); end
end
sgtitle(sprintf('P%d | %s plant | F3 step at 480 s',id,names{plant}));
exportgraphics(fig,[base '.png'],'Resolution',180);
if makeMovies
    v=VideoWriter([base '.avi'],'Motion JPEG AVI'); v.FrameRate=12; open(v);
    cleanup=onCleanup(@() close(v));
    for k=2:2:numel(t)
        for i=1:4
            for j=1:3
                set(lines(i,j),'XData',t(1:k),'YData',y{i,j}(1:k));
            end
        end
        drawnow; writeVideo(v,getframe(fig));
    end
end
end

function mpc = mpcDesign(A,B,C,N,Wz,Wu,Wdu,umin,umax,limit,w1,w2)
% Build the prediction matrices and fixed terms of the regulator.

    nx = size(A,1);
    nu = size(B,2);
    nz = size(C,1);

    PhiX = zeros(N*nz,nx);
    Gamma = zeros(N*nz,N*nu);
    markov = zeros(nz,nu,N);
    Apower = eye(nx);

    for i = 1:N
        rows = (i-1)*nz + (1:nz);

        markov(:,:,i) = C*Apower*B;   % C*A^(i-1)*B
        Apower = Apower*A;
        PhiX(rows,:) = C*Apower;     % C*A^i
    end

    for i = 1:N
        rows = (i-1)*nz + (1:nz);

        for j = 1:i
            cols = (j-1)*nu + (1:nu);
            Gamma(rows,cols) = markov(:,:,i-j+1);
        end
    end

    % DeltaU = Lambda*U - I0*uPrevious.
    Lambda = kron(eye(N),eye(nu));
    if N > 1
        Lambda = Lambda - kron(diag(ones(N-1,1),-1),eye(nu));
    end
    I0 = [eye(nu); zeros((N-1)*nu,nu)];

    WzBar  = kron(eye(N),Wz);
    WuBar  = kron(eye(N),Wu);
    WduBar = kron(eye(N),Wdu);

    weightedGamma = WzBar*Gamma;
    weightedLambda = WduBar*Lambda;

    Hz  = weightedGamma.'*weightedGamma;
    Hu  = WuBar.'*WuBar;
    Hdu = weightedLambda.'*weightedLambda;

    mpc.H = Hz + Hu + Hdu;
    mpc.Mz = -weightedGamma.'*WzBar;
    mpc.Mu = -Hu;
    mpc.Mdu = -weightedLambda.'*WduBar*I0;

    mpc.PhiX = PhiX;
    mpc.Gamma = Gamma;
    mpc.nu = nu;
    mpc.N = N;
    mpc.Lambda = Lambda;
    mpc.I0 = I0;
    mpc.lb = repmat(umin(:),N,1);
    mpc.ub = repmat(umax(:),N,1);
    mpc.maxMove = repmat(limit(:),N,1);
    % Decision order [U; S; T]. Equal diagonal weights on both outputs.
    q = N*nu; r = N*nz;
    E = eye(r); O = zeros(r); P = zeros(q,r);
    mpc.Hqp = blkdiag(mpc.H,w2^2*E,w2^2*E);
    mpc.gSlack = w1*ones(2*r,1);
    mpc.Aqp = [Lambda P P; Gamma E O; Gamma O -E];
    mpc.lower = [mpc.lb;zeros(2*r,1)];
    mpc.upper = [mpc.ub;inf(2*r,1)];
end

function out = mpcCompute(m,xhat,prev,R,Uref,L,B)
    [~,b] = mpcPredict(m,xhat,[]);
    g = m.Mz*(R(:)-b)+m.Mu*Uref(:)+m.Mdu*prev(:);
    p = m.I0*prev(:);
    q = numel(g); r = numel(b);
    bl = [p-m.maxMove;L-b;-inf(r,1)];
    bu = [p+m.maxMove;inf(r,1);B-b];
    % Hold previous admissible flows and cover any violations with slack.
    U0 = repmat(prev(:),m.N,1);
    Z0 = mpcPredict(m,xhat,U0);
    x0 = [U0;max(L-Z0,0);max(Z0-B,0)];
    [x,info] = qpsolver(m.Hqp,[g;m.gSlack],m.lower,m.upper,m.Aqp,bl,bu,x0);
    assert(info.exitflag>0 && ~isempty(x) && all(isfinite(x)),...
        'Soft MPC failed with exitflag %d',info.exitflag);
    out.info = info;
    out.U = x(1:q);
    out.u = x(1:m.nu);
    out.S = x(q+(1:r));
    out.T = x(q+r+(1:r));
    out.Z = mpcPredict(m,xhat,out.U);
    ax = m.Aqp*x;
    out.residual = max([0;m.lower-x;x-m.upper;bl-ax;ax-bu]);
    assert(out.residual<1e-5,'QP constraint violation');
    assert(norm(out.S-max(L-out.Z,0),inf)<1e-5 && ...
           norm(out.T-max(out.Z-B,0),inf)<1e-5,'Slack mismatch');
end

function [Z,b] = mpcPredict(mpc,xhat,U)
% Predict the stacked output deviations over the horizon.

    b = mpc.PhiX*xhat(:);

    Z = b;
    if ~isempty(U)
        Z = b + mpc.Gamma*U(:);
    end
end
