module MWE_Slicot
  implicit none
  private

  public :: say_hello
contains
  subroutine say_hello
    print *, "Hello, MWE_Slicot!"
  end subroutine say_hello
end module MWE_Slicot
