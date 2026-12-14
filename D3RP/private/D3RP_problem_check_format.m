function text = D3RP_problem_check_format(report, where)
% The text of a problem checker report: every error, warning and note,
% numbered, under "<where> problem check - <kind>:".
% pyKROGER: pykroger.d3rp.problem_check.format_report.
kinds = {'errors', 'warnings', 'notes'};
titles = {'Errors (the run stops)', 'Warnings', 'Notes'};
lines = {};
for c = 1:numel(kinds)
    messages = report.(kinds{c});
    if isempty(messages)
        continue
    end
    lines{end+1} = sprintf('%s problem check - %s:', where, titles{c});
    for m = 1:numel(messages)
        lines{end+1} = sprintf('  %d. %s', m, messages{m});
    end
end
text = strjoin(lines, newline);
end
