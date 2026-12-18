///////////////////////////////////////////////////////////////////////////////
//  Copyright Christopher Kormanyos 2024 - 2026.
//  Distributed under the Boost Software License,
//  Version 1.0. (See accompanying file LICENSE_1_0.txt
//  or copy at http://www.boost.org/LICENSE_1_0.txt)
//

#include <example/zeta_detail.h>
#include <extended_complex.h>

#include <boost/math/tools/toms748_solve.hpp>
#if defined(EXTENDED_COMPLEX_USE_CPP_BIN_FLOAT)
#include <boost/multiprecision/cpp_bin_float.hpp>
#else
#include <boost/multiprecision/cpp_dec_float.hpp>
#endif

#include <iomanip>
#include <iostream>
#include <sstream>
#include <utility>

namespace local
{
  namespace detail
  {
    #if !defined(EXTENDED_COMPLEX_REDUCE_TEST_DEPTH)
    constexpr unsigned multiprecision_digits10 { static_cast<unsigned>(UINT16_C(501)) };
    #else
    constexpr unsigned multiprecision_digits10 { static_cast<unsigned>(UINT16_C(101)) };
    #endif

    #if defined(EXTENDED_COMPLEX_USE_CPP_BIN_FLOAT)
    using multiprecision_float_type =
      boost::multiprecision::number<boost::multiprecision::cpp_bin_float<multiprecision_digits10>,
                                    boost::multiprecision::et_off>;
    #else
    using multiprecision_float_type =
      boost::multiprecision::number<boost::multiprecision::cpp_dec_float<multiprecision_digits10>,
                                    boost::multiprecision::et_off>;
    #endif
  }

  using complex_type = extended_complex::complex<detail::multiprecision_float_type>;

  using real_type = typename complex_type::value_type;

  using bracket_type = std::pair<real_type, real_type>;

  EXTENDED_COMPLEX_NOINLINE static auto find_riemann_root(const bracket_type& bt_val) -> complex_type
  {
    auto tol
    {
      [](const real_type& a, const real_type& b)
      {
        using std::fabs;

        const real_type delta { fabs(1 - (a / b)) };

        return (delta < real_type { std::numeric_limits<real_type>::epsilon() * static_cast<unsigned>(UINT8_C(64)) });
      }
    };

    static const real_type my_half { 0.5F };

    auto
      my_riemann_function
      {
        [](const real_type& y) -> real_type
        {
          return riemann_zeta(complex_type { my_half, y }).real();
        }
      };

    std::uintmax_t max_iter { static_cast<std::uintmax_t>(UINT8_C(64)) };

    const std::pair<real_type, real_type>
      result
      {
        boost::math::tools::toms748_solve(my_riemann_function, bt_val.first, bt_val.second, tol, max_iter)
      };

    {
      std::stringstream strm { };

      strm << std::setprecision(std::numeric_limits<real_type>::digits10) << result.first;

      std::cout << strm.str() << std::endl;
    }

    return { my_half, result.first };
  }
} // namespace local

auto example023a_riemann_zeta_zeros() -> bool
{
  using local::real_type;
  using local::bracket_type;

  const bracket_type
    bt_val0
    {
      real_type { static_cast<unsigned>(UINT16_C(141)) } / static_cast<unsigned>(UINT8_C(10)),
      real_type { static_cast<unsigned>(UINT16_C(142)) } / static_cast<unsigned>(UINT8_C(10)),
    };

  const bracket_type
    bt_val1
    {
      real_type { static_cast<unsigned>(UINT16_C(210)) } / static_cast<unsigned>(UINT8_C(10)),
      real_type { static_cast<unsigned>(UINT16_C(211)) } / static_cast<unsigned>(UINT8_C(10)),
    };

  const bracket_type
    bt_val2
    {
      real_type { static_cast<unsigned>(UINT16_C(250)) } / static_cast<unsigned>(UINT8_C(10)),
      real_type { static_cast<unsigned>(UINT16_C(251)) } / static_cast<unsigned>(UINT8_C(10)),
    };

  const bracket_type
    bt_val3
    {
      real_type { static_cast<unsigned>(UINT16_C(304)) } / static_cast<unsigned>(UINT8_C(10)),
      real_type { static_cast<unsigned>(UINT16_C(305)) } / static_cast<unsigned>(UINT8_C(10)),
    };

  const bracket_type
    bt_val4
    {
      real_type { static_cast<unsigned>(UINT16_C(329)) } / static_cast<unsigned>(UINT8_C(10)),
      real_type { static_cast<unsigned>(UINT16_C(330)) } / static_cast<unsigned>(UINT8_C(10)),
    };

  const bracket_type
    bt_val5
    {
      real_type { static_cast<unsigned>(UINT16_C(375)) } / static_cast<unsigned>(UINT8_C(10)),
      real_type { static_cast<unsigned>(UINT16_C(376)) } / static_cast<unsigned>(UINT8_C(10)),
    };

  const bracket_type
    bt_val6
    {
      real_type { static_cast<unsigned>(UINT16_C(409)) } / static_cast<unsigned>(UINT8_C(10)),
      real_type { static_cast<unsigned>(UINT16_C(410)) } / static_cast<unsigned>(UINT8_C(10)),
    };

  // Even though the constorl values are not explicitly used, they are
  // listed to a just higher than than 501 decimal digits of precision.

  // rz0: 14.13472514173469379045725198356247027078425711569924317568556746014996342980925676494901039317156101277920297154879743676614269146988225458250536323944713778041338123720597054962195586586020055556672583601077370020541098266150754278051744259130625448197865107230493872562973832157742039521572567480933214003499046803434626731442092037738548714137831735639699536542811307968053149168852906782082298049264338666734623320078758761792005604868054356801444424651065597568665903228686510544859444320624072727
  // rz1: 21.02203963877155499262847959389690277733434052490278175462952040358759858606889079971365851418015141953372547364247589138386506860373132126211882162437574166925654471184407119403130672564622779261488733743555205914739713282266247078907675381444072646684190607712756983405451402843992322253678826823611128927005758565327315886660421400090711510800900697200279987110175847519632216496865900574811247938691638351837234278073449023910103850457564121595839992100162183466911315872174805717031579358179772496
  // rz2: 25.01085758014568876321379099256282181865954967255799667249654200674509209844164427784023822455806244075047104614905577837829985152273080118813393358267168958722516981043873551292849372719199462297591267547869662885680773507003995772311402328427687366939987321958648775225009919245347497620857661233459973544355836753138126599776452903744849699479113789772206619930718997232254973227163005159161921279774087660006729149830812793066702735084951600198467054246949179669522551417931966539127341452167316023
  // rz3: 30.42487612585951321031189753058409132018156002371544018096214603699332938933327792029058429390208911063099171152739549911763322667118631939180722595671424334115590685468136558072417349844724959319040811632315019702348484163022140098562073971839201813302186806329822571975225002374685613697471249644262297792450405749067153457278865150651608324687970628177810457777225878919237386290011276030973568089049253006461289272753091944790200358938981942749551132391738427163810840049921119800692438718872969597
  // rz4: 32.93506158773918969066236896407490348881271560351703900928000344078481560863055100593884849613534872454960252528059758151357923778285775450603765301147268210982527271365947816607918650788117035383676547460173854812065178788659646659472878718602797165804267764854406669290939319311564550839175130079027998956265668392002487416516999086884501287640425095606414489302377479705325278240994775176594460744680987406706533829095891561420480022419840837514158443523780658475390820790124607050456010010225743896
  // rz5: 37.58617815882567125721776348070533282140559735083079321833300111362214908961853726473032910494582380347457774774619223537994096502226393628562482204748368808900366789035453755377790319090564409937583872127563431264305150749089712207746780155120432799298665143233154654885058679506034136254925996688209615328115603799526220323578487831107377614623014910557937901567716341125126537129565017674488645214983270201198449431532620803315317760746479507504056082083021363395086228822055133576955580359374648159
  // rz6: 40.91871901214749518739812691463325439572616596277727953616130366725328052872007128299600371988954687550366551967694546794491713649489859917565343675331050480915216875448752277922007000739719484178056445522301052855461197975790287089443672740462999540960473304096952622156284594842994492784618457878776163267898543627725386255690303818397327051495019666552771034974374881669599052859103048206296364783288020522199731882565801235122140906719168955810385357434108899792475906034575721899603930209474596558

  using local::complex_type;
  using local::find_riemann_root;

  // TODO: Find the roots with parallel-for, but also notice that
  // riemann_zeta(...) might not yet be strictly parallelizable.

  const complex_type rz0 { find_riemann_root(bt_val0) };
  const complex_type rz1 { find_riemann_root(bt_val1) };
  const complex_type rz2 { find_riemann_root(bt_val2) };
  const complex_type rz3 { find_riemann_root(bt_val3) };
  const complex_type rz4 { find_riemann_root(bt_val4) };
  const complex_type rz5 { find_riemann_root(bt_val5) };
  const complex_type rz6 { find_riemann_root(bt_val6) };

  const real_type my_real_tol { std::numeric_limits<real_type>::epsilon() * static_cast<unsigned>(UINT32_C(0x100000)) };

  // The correctness check simply computes the Riemann-Zeta function
  // of the root candidate that was found and performs an tol-check
  // on its absolute value.

  const bool result_rz0_is_ok { (abs(riemann_zeta(rz0)) < my_real_tol) };
  const bool result_rz1_is_ok { (abs(riemann_zeta(rz1)) < my_real_tol) };
  const bool result_rz2_is_ok { (abs(riemann_zeta(rz2)) < my_real_tol) };
  const bool result_rz3_is_ok { (abs(riemann_zeta(rz3)) < my_real_tol) };
  const bool result_rz4_is_ok { (abs(riemann_zeta(rz4)) < my_real_tol) };
  const bool result_rz5_is_ok { (abs(riemann_zeta(rz5)) < my_real_tol) };
  const bool result_rz6_is_ok { (abs(riemann_zeta(rz6)) < my_real_tol) };

  const bool
    result_is_ok
    {
         result_rz0_is_ok
      && result_rz1_is_ok
      && result_rz2_is_ok
      && result_rz3_is_ok
      && result_rz4_is_ok
      && result_rz5_is_ok
      && result_rz6_is_ok
    };

  return result_is_ok;
}
