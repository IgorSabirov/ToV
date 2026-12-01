// Run in the connected Work Mode JavaScript tool runtime. The working directory
// must contain the receipts scripts. Set localDir to their relative path.
async function collectTime03(run, attempt = 1, localDir = "experiments/EXP-time03-clock-transfer/receipts") {
  if (!Number.isSafeInteger(run) || !Number.isSafeInteger(attempt)
      || !/^[a-zA-Z0-9_./-]+$/.test(localDir)) {
    throw Error("Invalid run parameters");
  }
  const repository = "IgorSabirov/ToV";
  const pause = ms => new Promise(resolve => setTimeout(resolve, ms));
  let posted;

  function result(response) {
    const value = response.structuredContent || response.content;
    if (response.isError || value.error) throw Error(JSON.stringify(value).slice(0, 650));
    return value;
  }

  async function artifacts() {
    const response = await tools.mcp__codex_apps__github_fetch_workflow_run_artifacts({
      repo_full_name: repository,
      run_id: run,
    });
    return result(response).artifacts;
  }

  function publish(content) {
    // Collect the POST result independently of receipt detection.
    return tools.mcp__codex_apps__github_create_blob({
      repository_full_name: repository, content, encoding: "utf-8",
    }).then(response => ({sha: result(response).sha})).catch(error => ({error: String(error)}));
  }

  async function handle(request) {
    if (request.op === "ready") {
      for (let i = 0; i < 145; i++) {
        if ((await artifacts()).some(a => a.name === request.name && !a.expired)) return true;
        await pause(700);
      }
      throw Error("READY timeout");
    }
    if (request.op === "pause") {
      await pause(request.seconds * 1000);
      return true;
    }
    if (request.op === "confirm" || request.op === "gate") {
      if (request.op === "gate") posted = publish(request.text);
      const response = await posted;
      if (response.error) throw Error(response.error);
      return response.sha;
    }
    if (request.op !== "exchange" || request.run !== run || request.attempt !== attempt
        || !/^(E0[1-5]|M(0[1-9]|1[0-2]))$/.test(request.event)
        || !/^[0-9a-f]{40}$/.test(request.cue)) throw Error("Unexpected cue");

    posted = publish(request.text);
    const prefix = `time03r-${run}-${attempt}-${request.event}-${request.cue}-`;
    const deadline = Date.now() + 55000;
    while (Date.now() < deadline) {
      const found = (await artifacts()).filter(a => a.name.startsWith(prefix));
      if (found.length > 1) throw Error("Duplicate receipt");
      if (found.length) {
        const a = found[0];
        const raw = a.name.slice(prefix.length);
        if (a.expired || !/^[1-9][0-9]*$/.test(raw) || !Number.isSafeInteger(Number(raw))) {
          throw Error("Invalid artifact timestamp");
        }
        return {artifact_id: a.id, name: a.name, github_ns: Number(raw)};
      }
      await pause(160);
    }
    throw Error("Receipt timeout " + request.event);
  }

  const output = `local-${run}-${attempt}.jsonl`;
  let process = await tools.exec_command({
    cmd: `python -u ${localDir}/local.py ${run} ${attempt} ${output} --bridge`,
    tty: true, yield_time_ms: 100, max_output_tokens: 1000,
  });
  const session = process.session_id;
  let pending = "";
  for (;;) {
    pending += process.output || "";
    if (process.exit_code != null) {
      if (process.exit_code !== 0) throw Error(pending.slice(-950));
      return output;
    }
    const lines = pending.split(/\r?\n/);
    pending = lines.pop() || "";
    const commands = lines.filter(line => line.startsWith('{"op"'));
    if (commands.length > 1) throw Error("Overlapping local requests");
    if (commands.length === 0) {
      process = await tools.write_stdin({session_id: session, chars: "", yield_time_ms: 1000});
      continue;
    }
    let reply;
    try {
      reply = {value: await handle(JSON.parse(commands[0]))};
    } catch (error) {
      reply = {error: String(error)};
    }
    process = await tools.write_stdin({
      session_id: session, chars: JSON.stringify(reply) + "\n", yield_time_ms: 100,
      max_output_tokens: 1000,
    });
  }
}
