#include "shoebox.hh"

#include <cstdint>
#include <cstring>

namespace mxi {

namespace {

template <typename T> T take(const std::string &blob, std::size_t *at) {
  if (*at + sizeof(T) > blob.size()) {
    throw ReflError("the shoebox column ends in the middle of a record");
  }
  T value;
  std::memcpy(&value, blob.data() + *at, sizeof(T));
  *at += sizeof(T);
  return value;
}

template <typename T> void put(std::string *out, T value) {
  const auto *bytes = reinterpret_cast<const char *>(&value);
  out->append(bytes, sizeof(T));
}

} // namespace

void ShoeboxRecord::copy_mask(std::uint8_t *out) const {
  if (flag != 1) {
    std::memcpy(out, mask, n);
    return;
  }
  for (std::size_t k = 0; k < n; ++k) {
    std::int32_t m;
    std::memcpy(&m, mask + 4 * k, 4);
    if (m < 0 || m > 255)
      throw ReflError("a version 1 shoebox has a mask value of " +
                      std::to_string(m) + ", beyond a byte's");
    out[k] = static_cast<std::uint8_t>(m);
  }
}

std::vector<ShoeboxRecord> shoebox_records(const std::string &bytes,
                                           std::size_t rows) {
  std::vector<ShoeboxRecord> out;
  std::size_t at = 0;
  out.reserve(rows);
  for (std::size_t i = 0; i < rows; ++i) {
    ShoeboxRecord r;
    r.panel = take<std::int32_t>(bytes, &at);
    for (std::int32_t &v : r.bbox)
      v = take<std::int32_t>(bytes, &at);
    r.flag = take<std::uint8_t>(bytes, &at);
    const std::int32_t *b = r.bbox;
    if (b[1] < b[0] || b[3] < b[2] || b[5] < b[4]) {
      throw ReflError("a shoebox has a bounding box with a negative extent");
    }
    // The byte after the box is the record's version: DIALS writes 1, with
    // the mask a 4-byte integer a voxel, or 2, with it one byte, which is what
    // mxi writes. Both are read; the mask's flags all fit in a byte.
    if (r.flag != 1 && r.flag != 2) {
      throw ReflError("a shoebox record is of version " +
                      std::to_string(static_cast<std::int32_t>(r.flag)) +
                      ", where 1 and 2 are known");
    }
    r.n = static_cast<std::size_t>(b[1] - b[0]) *
          static_cast<std::size_t>(b[3] - b[2]) *
          static_cast<std::size_t>(b[5] - b[4]);
    const std::size_t mask_bytes = r.flag == 1 ? 4 : 1;
    if (at + (8 + mask_bytes) * r.n > bytes.size()) {
      throw ReflError("the shoebox column ends in the middle of a record");
    }
    r.data = bytes.data() + at;
    r.mask = r.data + 4 * r.n;
    r.background = r.mask + mask_bytes * r.n;
    at += (8 + mask_bytes) * r.n;
    out.push_back(r);
  }
  // Exactly, not nearly. A layout that leaves bytes over is wrong somewhere
  // earlier, and the boxes already read would be wrong with it.
  if (at != bytes.size()) {
    throw ReflError("the shoebox column has " +
                    std::to_string(bytes.size() - at) +
                    " bytes left over after " + std::to_string(rows) +
                    " records; the layout does not match this file");
  }
  return out;
}

std::vector<Shoebox> decode_shoeboxes(const Table &table) {
  std::vector<Shoebox> out;
  const auto it = table.opaque().find("shoebox");
  if (it == table.opaque().end())
    return out;
  const std::vector<ShoeboxRecord> records =
      shoebox_records(it->second.bytes, table.nrows);
  out.reserve(records.size());
  for (const ShoeboxRecord &r : records) {
    Shoebox box;
    box.panel = r.panel;
    std::memcpy(box.bbox, r.bbox, sizeof box.bbox);
    box.flag = r.flag;
    box.data.resize(r.n);
    std::memcpy(box.data.data(), r.data, 4 * r.n);
    box.mask.resize(r.n);
    r.copy_mask(box.mask.data());
    box.background.resize(r.n);
    std::memcpy(box.background.data(), r.background, 4 * r.n);
    out.push_back(std::move(box));
  }
  return out;
}

Table select_rows_with_shoeboxes(const Table &table,
                                 const std::vector<std::size_t> &rows) {
  Table out = select_rows(table, rows);
  const auto it = table.opaque().find("shoebox");
  if (it == table.opaque().end())
    return out;
  const std::vector<Shoebox> boxes = decode_shoeboxes(table);
  std::vector<Shoebox> kept;
  kept.reserve(rows.size());
  for (std::size_t r : rows) {
    if (r >= boxes.size())
      throw ReflError("a row past the shoeboxes' end was selected");
    kept.push_back(boxes[r]);
  }
  Table::Opaque column;
  column.type = it->second.type;
  column.rows = kept.size();
  column.bytes = encode_shoeboxes(kept);
  out.set_opaque("shoebox", std::move(column));
  return out;
}

Table concat_rows_with_shoeboxes(const std::vector<Table> &tables) {
  std::size_t with = 0;
  for (const Table &t : tables)
    with += t.opaque().count("shoebox");
  if (with == 0)
    return concat_rows(tables);
  if (with != tables.size())
    throw ReflError("some tables have shoeboxes and some do not");
  std::vector<Table> bare;
  bare.reserve(tables.size());
  for (const Table &t : tables) {
    Table copy = t;
    copy.remove_opaque("shoebox");
    bare.push_back(std::move(copy));
  }
  Table out = concat_rows(bare);
  std::vector<Shoebox> all;
  all.reserve(out.nrows);
  for (const Table &t : tables) {
    std::vector<Shoebox> boxes = decode_shoeboxes(t);
    for (Shoebox &b : boxes)
      all.push_back(std::move(b));
  }
  if (all.size() != out.nrows)
    throw ReflError("the shoeboxes and the rows do not agree in number");
  Table::Opaque column;
  column.type = tables.front().opaque().at("shoebox").type;
  column.rows = all.size();
  column.bytes = encode_shoeboxes(all);
  out.set_opaque("shoebox", std::move(column));
  return out;
}

void to_dials_convention(Shoebox *box) {
  if (box == nullptr)
    return;
  for (std::uint8_t &m : box->mask) {
    if ((m & shoebox_mask::kValid) == 0)
      m = 0;
  }
}

std::string encode_shoeboxes(const std::vector<Shoebox> &boxes) {
  std::string out;
  for (const Shoebox &box : boxes) {
    put(&out, box.panel);
    for (std::int32_t v : box.bbox)
      put(&out, v);
    // Version 2 always, the layout written here -- a mask a byte a voxel --
    // whatever version the box was read from: a version 1 box from DIALS,
    // its masks narrowed on reading, labelled 1 again would be unreadable.
    put(&out, static_cast<std::uint8_t>(2));
    const std::size_t n = box.size();
    if (box.data.size() != n || box.mask.size() != n ||
        box.background.size() != n) {
      throw ReflError("a shoebox's arrays do not match its bounding box");
    }
    out.append(reinterpret_cast<const char *>(box.data.data()), 4 * n);
    out.append(reinterpret_cast<const char *>(box.mask.data()), n);
    out.append(reinterpret_cast<const char *>(box.background.data()), 4 * n);
  }
  return out;
}

} // namespace mxi
