// power_state.mjs - is this machine on mains power? (shared by the benches)
//
// On battery the CPU-bound phases (engine boot, arrange) run roughly twice as
// slowly on a laptop, so a timing run taken unplugged is not comparable with
// one taken on mains. Linux only: a supply of type "Mains" (not "Battery" -
// wireless peripherals list their own batteries, online=1) reports online.
// mains is null where this cannot be read (other OSes, desktops without a
// Mains entry): recorded, not refused.
import { readFileSync, readdirSync } from 'node:fs';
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
