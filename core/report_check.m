function passed = report_check(label, error_value, tolerance)
% Prints one PASS/FAIL line of a verification: the error measure
% error_value must not exceed tolerance.  Returns true when it passes.
passed = error_value <= tolerance;
if passed
    tag = 'PASS';
else
    tag = 'FAIL';
end
fprintf('  [%s] %-62s %10.3e  (tolerance %.1e)\n', tag, label, error_value, tolerance);
end
