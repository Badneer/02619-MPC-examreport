%% Problem 10 - Hard input bounds and soft output bounds
scriptFolder = fileparts(mfilename('fullpath'));  % Problem 10
projectFolder = fileparts(scriptFolder);          % Repository root

modelFile = fullfile(projectFolder,'Problem 6','Models61.mat');

data = load(modelFile, ...
    'sysIdentified_d','AdSDE','BdSDE','CdSDE','Ts');
%% 1. Models and controller settings

[A4,B4,C4,D4] = ssdata(data.sysIdentified_d);
assert(all(D4(:) == 0), 'This prediction assumes D = 0.');

A5 = data.AdSDE;
B5 = data.BdSDE;
C5 = data.CdSDE;

Ts = data.Ts;
N = 60;                    % Prediction horizon in samples

Wz  = eye(2);               % Level tracking
Wu  = 0.01*eye(2);          % Deviation from preferred pump flows
Wdu = 0.10*eye(2);          % Flow changes between samples


% Save as <repository>/Problem 10/Run10.m. Run Problem 6/Run61.m first.
addpath(fullfile(projectFolder,'Problem 7'));
assert(exist('qpsolver','file')==2,'Missing Problem 7/qpsolver.m');
us = [300;300];                  % nominal physical flows, cm^3/s
Fprev = us;                      % last applied physical command
uPrevious = Fprev-us;            % deviation coordinates
Fmin = [0;0]; Fmax = [500;500];  % same assumptions as Problem 3
moveLimit = [10;10];             % experiment, cm^3/s per sample
R = repmat([2;0],N,1);           % level deviations, cm
Uref = zeros(2*N,1);

%% Problems 10.1-10.3. Single-horizon predictions, Lecture 7 slide 32.
% Columns A and B contain level limits in deviations (cm).
lo = [-1 -1; -0.5 -0.05];
hi = [3 1.5; 0.5 0.05];
w1 = 0.1; w2 = 2;  % per slack: w1*s + 0.5*(w2*s)^2
mpc4 = mpcDesign(A4,B4,C4,N,Wz,Wu,Wdu,Fmin-us,Fmax-us,moveLimit,w1,w2);
mpc5 = mpcDesign(A5,B5,C5,N,Wz,Wu,Wdu,Fmin-us,Fmax-us,moveLimit,w1,w2);
models = {mpc4,mpc5};
results10 = cell(2,2);
tz = (1:N)*Ts;
for j=1:2
    m = models{j};
    xhat = zeros(size(m.PhiX,2),1);
    % Recompute the Problem 9 optimum without output bounds.
    p = m.I0*uPrevious;
    g9 = m.Mz*(R-m.PhiX*xhat)+m.Mu*Uref+m.Mdu*uPrevious;
    [U9,flag9] = qpsolver(m.H,g9,m.lb,m.ub,m.Lambda,...
        p-m.maxMove,p+m.maxMove,repmat(uPrevious,N,1));
    assert(flag9.exitflag>0,'Problem 9 solver failed');
    Z9 = reshape(mpcPredict(m,xhat,U9),2,N);
    figure('Name',sprintf('Problem 10 | P%d model',j+3));
    tiledlayout(3,2);
    for a=1:2
        L = repmat(lo(:,a),N,1);
        B = repmat(hi(:,a),N,1);
        out = mpcCompute(m,xhat,uPrevious,R,Uref,L,B);
        out.F = reshape(out.U,2,N)+us;
        out.dF = diff([Fprev out.F],1,2);
        out.Z9 = Z9;
        out.U9 = U9;
        results10{j,a} = out;
        err = norm(out.U-U9,inf);
        if a==1 && all(Z9(:)>=L & Z9(:)<=B)
            assert(err<1e-3 && max(abs([out.S;out.T]))<1e-5,'Inactive bound test failed');
        end
        fprintf('\nP%d case %c | flag %d | max QP violation %.2e | max input difference vs P9 %.6f\n',...
            j+3,64+a,out.info.exitflag,out.residual,err);
        Z = reshape(out.Z,2,N);
        S = reshape(out.S,2,N);
        T = reshape(out.T,2,N);
        disp(table((1:2)',out.F(:,1),max(Z,[],2),max(S,[],2),max(T,[],2),...
            'VariableNames',{'Tank','FirstFlow','PeakLevelDev','MaxLowerSlack','MaxUpperSlack'}))
        if a==2
            for i=1:2
                nexttile(i)
                plot(tz,Z9(i,:),'--',tz,Z(i,:),'LineWidth',1.5); hold on
                yline(R(i),'k:'); yline(lo(i,a),'r--'); yline(hi(i,a),'r--');
                title(sprintf('P%d, tank %d | case B',j+3,i))
                ylabel('Level deviation [cm]'); grid on
                legend('Problem 9','Problem 10','Target','Lower','Upper','Location','best')
                nexttile(2+i)
                plot(tz,S(i,:),tz,T(i,:),'LineWidth',1.4); grid on
                ylabel('Slack [cm]'); legend('Lower','Upper')
                nexttile(4+i)
                stairs([0 tz],out.F(i,[1:end end]),'LineWidth',1.4); grid on
                ylabel(sprintf('F_%d [cm^3/s]',i)); xlabel('Time ahead [s]')
            end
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
