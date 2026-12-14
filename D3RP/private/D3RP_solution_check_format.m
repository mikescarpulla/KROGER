function text = D3RP_solution_check_format(rows)
% The summary of a solution checks table (D3RP_solution_check_run.m): the
% counts, then one line per check; a failed check is marked WARNING.
% pyKROGER: pykroger.d3rp.solution_check.format_checks.
statuses = {rows.status};
lines = {sprintf('Solution check: %d passed, %d failed, %d info, %d not checked', sum(strcmp(statuses, 'pass')), sum(strcmp(statuses, 'fail')), sum(strcmp(statuses, 'info')), sum(strcmp(statuses, 'not checked')))};
for k = 1:numel(rows)
    row = rows(k);
    value = '';
    if isfinite(row.value)
        value = sprintf('%.3g', row.value);
    end
    tolerance = '';
    if isfinite(row.tolerance)
        tolerance = sprintf(' (tolerance %.3g)', row.tolerance);
    end
    mark = '';
    if strcmp(row.status, 'fail')
        mark = 'WARNING ';
    end
    line = sprintf('  %s%-22s %-11s %s%s  %s', mark, row.name, row.status, value, tolerance, row.detail);
    lines{end+1} = deblank(line);
end
text = strjoin(lines, newline);
end
