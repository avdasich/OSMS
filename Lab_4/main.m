clear;
clc;
close all;

m = 5;
N = 2^m - 1;
a = gold(2, 9, m);
b = gold(3, 4, m);
u = 2*a - 1;
v = 2*b - 1;

fprintf('Последовательность 1: '); fprintf('%d', a); fprintf('\n');
properties(a);
fprintf('Последовательность 2: '); fprintf('%d', b); fprintf('\n');

properties(b);

r = xcorr(u, u);
s = xcorr(v, u);
ac = zeros(1, N+1);
cc = zeros(1, N+1);
for k = 0:N-1
    ac(k+1) = r(N+k)/N;
    cc(k+1) = s(N+k)/N;
    if k > 0
        ac(k+1) = ac(k+1) + r(k)/N;
        cc(k+1) = cc(k+1) + s(k)/N;
    end
end
ac(end) = ac(1);
cc(end) = cc(1);

z = u - mean(u);
linear = autocorr(u, 'NumLags', N-1);
check = zeros(1, N+1);
check(1) = 1;
for k = 1:N-1
    check(k+1) = (linear(k+1)+linear(N-k+1))*sum(z.^2)/N + mean(u)^2;
end
check(end) = 1;
assert(max(abs(check-ac)) < 1e-10);

fprintf('\nСдвиг | Последовательность 1 | АКФ | Последовательность 2 | ВКФ\n');
for k = 0:N
    fprintf('%2d | ', k);
    fprintf('%d', circshift(a, -k));
    fprintf(' | %.6f | ', ac(k+1));
    fprintf('%d', circshift(b, -k));
    fprintf(' | %.6f\n', cc(k+1));
end

if ~exist('images', 'dir')
    mkdir('images');
end
figure;
stem(0:N, ac, 'filled'); grid on;
xlabel('Сдвиг, lag'); ylabel('R_{aa}'); title('Автокорреляция');
exportgraphics(gcf, 'images/acf.png');
figure;
stem(0:N, cc, 'filled'); grid on;
xlabel('Сдвиг, lag'); ylabel('R_{ab}'); title('Взаимная корреляция');
exportgraphics(gcf, 'images/ccf.png');

function seq = gold(xn, yn, m)
    x = bitget(xn, m:-1:1);
    y = bitget(yn, m:-1:1);
    seq = zeros(1, 2^m-1);
    for t = 1:length(seq)
        seq(t) = xor(x(5), y(5));
        fx = xor(x(4), x(5));
        fy = xor(y(2), y(5));
        x = [fx x(1:4)];
        y = [fy y(1:4)];
    end
end

function properties(a)
    n = length(a);
    fprintf('Единиц: %d, нулей: %d\n', sum(a), n-sum(a));
    start = find(a ~= circshift(a, 1), 1);
    if isempty(start)
        fprintf('Длина серии: %d, количество: 1\n', n);
        return;
    end
    b = circshift(a, 1-start);
    edges = [0 find(diff(b) ~= 0) n];
    lengths = diff(edges);
    for k = 1:n
        count = sum(lengths == k);
        if count > 0
            fprintf('Длина серии: %d, количество: %d\n', k, count);
        end
    end
end
