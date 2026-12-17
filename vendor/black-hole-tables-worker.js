import { buildTables } from './black-hole-tables.js?v=2';

self.onmessage = ({ data: distance }) => {
  const tables = buildTables(distance);
  self.postMessage(tables, Object.values(tables).map(data => data.buffer));
};
