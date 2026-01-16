mod tests {
    use nalgebra::base::*;
    const E_TEST: f32 = 10E6;
    const NU_TEST: f32 = 0.333;
    const TENSOR_TEST: Matrix3<f32> = Matrix3::new(
        1.0, 1.5, 2.5,
        1.5, 2.0, 3.5,
        2.5, 3.5, 3.0
    );

    /// internal function to compare floats
    fn float_cmp(a: f32, b: f32, epsilion: f32) -> bool {
        let delta = (a-b).abs();
        let t = delta <= epsilion;
        return t
    }


    #[test]
    fn test_voigt() {
        let test_input: Matrix3<f32> = Matrix3::new(
            1.0, 6.0, 5.0,
            0.0, 2.0, 4.0,
            0.0, 0.0, 3.0,
        );
        let desired_output: Matrix1x6<f32> = Matrix1x6::new(
            1.0,
            2.0,
            3.0,
            4.0,
            5.0,
            6.0
        );
        let o = crate::core::as_voigt(test_input);
        assert_eq!(o, desired_output);
    }

    #[test]
    fn lame_lambda() {
        let r = crate::core::lame_lambda(E_TEST, NU_TEST);
        let t = (NU_TEST*E_TEST)/((1.0+NU_TEST) * (1.0-2.0*NU_TEST));
        assert!(
            float_cmp(r, t, 0.01)
        )
    }

    #[test]
    fn g() {
        let r = crate::core::elastic_g(E_TEST, NU_TEST);
        let f = E_TEST/(2.0*(1.0+NU_TEST));
        assert!(
            float_cmp(r, f, 0.01)
        )
    }

    #[test]
    fn invar1() {
        let r = crate::core::invar1(TENSOR_TEST);
        let f = TENSOR_TEST.trace();
        assert!(
            float_cmp(r, f, 0.01)
        )
    }

    #[test]
    fn invar2() {
        let r = crate::core::invar2(TENSOR_TEST);
        println!("r:{r}");
        assert!(
            float_cmp(r, -66.0_f32, 0.01)
        )
    }

    #[test]
    fn invar3 () {
        let r = crate::core::invar3(TENSOR_TEST);
        assert!(
            float_cmp(r, TENSOR_TEST.determinant(), 0.01)
        )
    }
}
