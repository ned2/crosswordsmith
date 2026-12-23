// power_state.mjs - is this machine on mains power, and idle? (shared by the benches)
//
// On battery the CPU-bound phases (engine boot, arrange) run roughly twice as
// slowly on a laptop, so a timing run taken unplugged is not comparable with
// one taken on mains. Linux only: a supply of type "Mains" (not "Battery" -
// wireless peripherals list their own batteries, online=1) reports online.
// mains is null where this cannot be read (other OSes, desktops without a
// Mains entry): recorded, not refused.
import { readFileSync, readdirSync } from 'node:fs';
import os from 'node:os';
import path from 'node:path';

export function powerState() {
  const dir = '/sys/class/power_supply';
  try {
    for (const name of readdirSync(dir)) {
      const read = (f) => { try { return readFileSync(path.join(dir, name, f), 'utf8').trim(); } catch { return null; } };
      if (read('type') === 'Mains') return { mains: read('online') === '1', source: name };
    }
  } catch { /* no sysfs */ }
  return { mains: null, source: null };
}

// Other work on the machine skews a timing: wait until the 1-minute load
// average is at most 2, and give up after 10 minutes.
export async function waitForQuiet(maxLoad = 2) {
  for (let i = 0; os.loadavg()[0] > maxLoad; i++) {
    if (i === 0) console.error(`load ${os.loadavg()[0].toFixed(1)}: waiting until it is ${maxLoad} or less`);
    if (i === 200) throw new Error(`load average still above ${maxLoad} after 10 minutes`);
    await new Promise((r) => setTimeout(r, 3000));
  }
}
