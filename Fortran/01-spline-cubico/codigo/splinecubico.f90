program splinecubico
        use modulo_mat
        use modulo_leer

        implicit none
        !Variables para lectura
        real(8),allocatable :: x(:),f(:)
        integer:: i
        character(20)::nombre_archivo

        !Variables del spline
        real(8)::x_int,S,func_real,error
        

        nombre_archivo = "datos.dat"

        !Leer los datos desde el archivo
        call otra_encabezado(nombre_archivo,x,f)
        i=size(x)
        print*,"Numero de size",size(x)
        write(*,"('x =', *(1x, f12.8))")x
        write(*,"('f(x) =', *(1x, f12.8))")f

        print*,"Valor de X donde interpolar"
        read(*,*) x_int

        call cubicspline(i,x,f,x_int,S)

        print*, "Resultado de la interpolacion es:",S

        print*, "Comparo con f(x)=xcos(x)-2x^+3-1"
        func_real=x_int*cos(x_int)-2.0d0*(x_int)**2+3.0d0*(x_int)-1

        print*,func_real

        error=abs(S-func_real)
        print*, "Error absoluto=",error


end program splinecubico

