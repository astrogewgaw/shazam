#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>
#include <shazam/frb.h>
#include <shazam/tel.h>

#include <cstring>
#include <memory>
#include <vector>

using namespace shazam;

/** Private keys, so the tests never touch a real ring buffer. **/
constexpr int TESTTELHDR = 0x5A7001;
constexpr int TESTTELBUF = 0x5A7002;
constexpr int TESTFRBHDR = 0x5A7003;
constexpr int TESTFRBBUF = 0x5A7004;

namespace {
  HeaderInfo makeinfo(int nf = 64, int nbeams = 3, bool flipped = false) {
    HeaderInfo info;
    info.nf = nf;
    info.bw = 200.0;
    info.df = info.bw / nf;
    info.fh = 750.0;
    info.dt = 1.31072e-3;
    info.flipped = flipped;
    info.ra = 1.2;
    info.dec = -0.3;
    info.source = "J0000+0000";
    info.observer = "tester";
    info.gtaccode = "99_001";
    info.gtactitle = "Shazam tests";
    info.beammode = "PC";
    info.nstokes = 1;
    info.antmaskpol1 = 0b1011;
    info.antmaskpol2 = 0b0110;
    info.hostid = 2;
    info.beamid = 2;
    info.hostname = "rggpu22";
    info.nbeams = 16 * nbeams;
    info.nbeamspernode = nbeams;
    info.npcbaselines = 10;
    for (int i = 0; i < nbeams; ++i) {
      info.beamras.push_back(1.2 + 1e-3 * i);
      info.beamdecs.push_back(-0.3 - 1e-3 * i);
    }
    return info;
  }

  std::unique_ptr<BeamHeaderType> makehdr(const HeaderInfo& info) {
    auto hdr = std::make_unique<BeamHeaderType>();
    std::memset(hdr.get(), 0, sizeof(BeamHeaderType));
    writehdr(hdr.get(), info);
    return hdr;
  }

  /** A pattern that covers the whole int8 range, negative values included. **/
  int8_t pattern(int rec, int beam, long i) { return (int8_t)((rec * 31 + beam * 7 + i) % 256 - 128); }
}  // namespace

TEST_CASE("parsehdr inverts writehdr") {
  for (bool flipped : {false, true}) {
    HeaderInfo info = makeinfo(64, 3, flipped);
    auto hdr = makehdr(info);
    HeaderInfo back = parsehdr(hdr.get());
    CHECK(back.nf == info.nf);
    CHECK(back.flipped == flipped);
    CHECK(back.df == doctest::Approx(info.df));
    CHECK(back.bw == doctest::Approx(info.bw));
    CHECK(back.fh == doctest::Approx(info.fh));
    CHECK(back.dt == doctest::Approx(info.dt));
    CHECK(back.source == info.source);
    CHECK(back.beammode == "PC");
    CHECK(back.hostname == info.hostname);
    CHECK(back.antspol1 == std::vector<std::string>{"C00", "C01", "C03"});
    CHECK(back.nbeamspernode == 3);
    REQUIRE(back.beamras.size() == 3);
    CHECK(back.beamras[2] == doctest::Approx(info.beamras[2]).epsilon(1e-6));
    CHECK(back.beamdecs[1] == doctest::Approx(info.beamdecs[1]).epsilon(1e-6));
  }
}

TEST_CASE("flipband flips the sign and moves the frequency by the bandwidth") {
  auto hdr = makehdr(makeinfo(64, 1, true));
  double f0 = hdr->ScanTab[0].source.freq[0];
  flipband(hdr.get());
  CHECK(hdr->ScanTab[0].source.net_sign[0] == 1);
  CHECK(hdr->ScanTab[0].source.freq[0] == doctest::Approx(f0 + 200e6));
  flipband(hdr.get());
  CHECK(hdr->ScanTab[0].source.net_sign[0] == -1);
  CHECK(hdr->ScanTab[0].source.freq[0] == doctest::Approx(f0));
}

TEST_CASE("the band edges do not move when the band is flipped") {
  auto hdr = makehdr(makeinfo(64, 1, true));
  HeaderInfo before = parsehdr(hdr.get());
  flipband(hdr.get());
  HeaderInfo after = parsehdr(hdr.get());
  CHECK(before.flipped);
  CHECK_FALSE(after.flipped);
  CHECK(after.fh == doctest::Approx(before.fh));
  CHECK(after.fl == doctest::Approx(before.fl));
}

TEST_CASE("TEL ring buffer round trip with signed data") {
  TELRing::destroy(TESTTELHDR, TESTTELBUF);
  HeaderInfo info = makeinfo(64, 3);
  auto hdr = makehdr(info);
  {
    TELRing writer(*hdr, TESTTELHDR, TESTTELBUF);
    CHECK(writer.mode() == WRITE);
    CHECK(writer.issigned());
    CHECK(writer.blksize() == 800L * 64);
    CHECK(writer.rec(0).beg_off == writer.dataoffset());
    CHECK(writer.rec(1).beg_off == writer.dataoffset() + writer.recsize());

    /** Write 10 blocks, so the ring wraps. Block seq goes to record seq % MaxRecs. **/
    std::vector<int8_t> buf(writer.blksize());
    for (unsigned seq = 0; seq < 10; ++seq) {
      int r = seq % TELRing::maxrecs();
      for (int b = 0; b < writer.nbeams(); ++b) {
        for (long i = 0; i < writer.blksize(); ++i) buf[i] = pattern(seq, b, i);
        writer.putrec(r, b, buf.data());
      }
      writer.rec(r).rec_seq = seq;
      writer.rec(r).rec_flag = GoodData;
      writer.bufptr()->rec_ind = seq + 1;
      writer.bufptr()->blk_seq[writer.blkind()] = seq;
      writer.bufptr()->blk_ind = (writer.blkind() + 1) % MaxBLK;
    }
    writer.bufptr()->acq_flag = 0;

    TELRing reader(TESTTELHDR, TESTTELBUF);
    CHECK(reader.mode() == READ);
    CHECK(reader.nf() == 64);
    CHECK(reader.nbeams() == 3);
    CHECK(reader.acqok());
    CHECK(reader.curblk() == 9);
    CHECK(reader.lastseq() == 9);
    CHECK(reader.currec() == 9 % TELRing::maxrecs());
    CHECK(reader.findrec(1) == -1);  // Overwritten by block 9.
    CHECK(reader.findrec(5) == 5);

    for (unsigned seq : {2u, 7u, 9u}) {
      for (int b = 0; b < 3; ++b) {
        std::vector<int8_t> got = reader.getblk(b, seq);
        bool same = true;
        for (long i = 0; i < reader.blksize(); ++i) same &= (got[i] == pattern(seq, b, i));
        CHECK(same);
      }
    }
    CHECK(reader.view(4, 0).data[0] == pattern(4, 0, 0));
    CHECK_THROWS(reader.getblk(0, 1));
    CHECK_THROWS(reader.getblk(3, 5));

    /** A slice that crosses a record boundary: samples 790..810 of beam 1. **/
    double dt = reader.dt();
    std::vector<int8_t> slice = reader.getslice(1, (8 * 800 + 790) * dt, (8 * 800 + 810) * dt);
    REQUIRE(slice.size() == 20 * 64);
    CHECK(slice[0] == pattern(8, 1, 790 * 64));
    CHECK(slice[10 * 64 + 5] == pattern(9, 1, 5));
  }
  TELRing::destroy(TESTTELHDR, TESTTELBUF);
}

TEST_CASE("FRB ring buffer layout and availability") {
  FRBRing::destroy(TESTFRBHDR, TESTFRBBUF);
  HeaderInfo info = makeinfo(16, 2);
  auto hdr = makehdr(info);
  {
    FRBRing writer(*hdr, TESTFRBHDR, TESTFRBBUF);
    CHECK_FALSE(writer.issigned());
    CHECK(writer.empty());
    CHECK(writer.blksize() == 25600L * 16);

    std::vector<uint8_t> sub(writer.subsize());
    for (unsigned seq = 0; seq < 3; ++seq) {
      for (int b = 0; b < writer.nbeams(); ++b)
        for (int s = 0; s < FRBRing::subblks(); ++s) {
          for (long i = 0; i < writer.subsize(); ++i) sub[i] = (uint8_t)(seq * 50 + b * 20 + s);
          writer.putsub(seq % FRBRing::maxblks(), b, s, sub.data());
        }
      writer.bufptr()->curblk = seq + 1;
      writer.bufptr()->currec = (seq + 1) % FRBRing::maxblks();
      writer.bufptr()->empty = 0;
    }

    FRBRing reader(TESTFRBHDR, TESTFRBBUF);
    CHECK(reader.nbeams() == 2);
    CHECK(reader.available(0));
    CHECK(reader.available(2));
    CHECK_FALSE(reader.available(3));  // Being written.
    std::vector<uint8_t> blk = reader.getblk(1, 2);
    CHECK(blk[0] == 2 * 50 + 20);
    CHECK(blk[31 * reader.subsize()] == 2 * 50 + 20 + 31);

    /** Slot s, beam b sits at ((s * nbeams) + b) * blksize from the start of the data. **/
    uint8_t* data = (uint8_t*)reader.bufptr() + sizeof(BeamBufferType);
    CHECK(data[(1 * 2 + 0) * reader.blksize()] == 50);
    CHECK_THROWS(reader.getblk(0, 3));

    /** Simulate the ring moving on: block 0 is overwritten once block 12 is being written. **/
    writer.bufptr()->curblk = 12;
    CHECK_FALSE(reader.available(0));
    CHECK(reader.available(1));
  }
  FRBRing::destroy(TESTFRBHDR, TESTFRBBUF);
}
