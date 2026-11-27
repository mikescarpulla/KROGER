function ok = ex_check(label, value, tol)
% Prints one PASS/FAIL line: value must be <= tol (value is an error measure).
ok = value <= tol;
if ok
    tag = 'PASS';
else
    tag = 'FAIL';
end
fprintf('  [%s] %-62s %10.3e  (tolerance %.1e)\n', tag, label, value, tol);
end
